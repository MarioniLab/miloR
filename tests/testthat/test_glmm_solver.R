context("Testing NB-GLMM solver accuracy: offsets, glmmTMB agreement, variance components")
suppressWarnings({
    library(miloR)
})

##### ------- Simulators ------- #####
# NB counts with a batch random effect and library-size offsets
simBatchNB <- function(n=90, n.batch=8, batch.sd=0.5, theta=10, beta=c(log(0.02), 0.3)){
    batch <- factor(sample(seq_len(n.batch), n, replace=TRUE), levels=seq_len(n.batch))
    x <- rbinom(n, 1, 0.4)
    libsize <- round(runif(n, 2000, 8000))
    b <- rnorm(n.batch, 0, batch.sd)
    eta <- log(libsize) + beta[1] + beta[2]*x + b[as.integer(batch)]
    y <- rnbinom(n, mu=exp(eta), size=theta)
    X <- cbind(Intercept=1, x=x)
    Z <- matrix(paste0("B", as.integer(batch)), ncol=1, dimnames=list(NULL, "batch"))
    list(y=y, X=X, Z=Z, offsets=log(libsize), batch=batch,
         random.levels=list(batch=paste0("B", seq_len(n.batch))))
}

# NB counts for sibships with a polygenic random effect: kinship 1 on the diagonal, 0.5 between sibs
simSibNB <- function(n.fam=30, sibs=3, sigma2.g=0.5, theta=10, beta=c(log(100), 0.3)){
    n <- n.fam * sibs
    K <- kronecker(diag(n.fam), matrix(0.5, sibs, sibs) + diag(0.5, sibs))
    rownames(K) <- colnames(K) <- paste0("S", seq_len(n))
    g <- drop(t(chol(K)) %*% rnorm(n, 0, sqrt(sigma2.g)))
    x <- rbinom(n, 1, 0.4)
    y <- rnbinom(n, mu=exp(beta[1] + beta[2]*x + g), size=theta)
    X <- cbind(Intercept=1, x=x)
    Z <- diag(n)
    colnames(Z) <- paste0("Genetic", seq_len(n))
    list(y=y, X=X, Z=Z, K=K, random.levels=list(Genetic=colnames(Z)))
}

ctrl <- glmmControl.defaults()
ctrl$max.iter <- 100

##### ------- (a) offsets enter the linear predictor once ------- #####
test_that("A constant shift of the offsets changes only the intercept", {
    set.seed(1001)
    d <- simBatchNB()
    shift <- 5
    fit0 <- suppressWarnings(fitGLMM(X=d$X, Z=d$Z, y=d$y, offsets=d$offsets, random.levels=d$random.levels,
                                     REML=FALSE, glmm.control=ctrl, dispersion=10, solver="Fisher",
                                     dispersion.method="fixed"))
    fit1 <- suppressWarnings(fitGLMM(X=d$X, Z=d$Z, y=d$y, offsets=d$offsets + shift, random.levels=d$random.levels,
                                     REML=FALSE, glmm.control=ctrl, dispersion=10, solver="Fisher",
                                     dispersion.method="fixed"))
    expect_true(fit0$converged)
    expect_true(fit1$converged)
    expect_equal(unname(fit1$FE[1] - fit0$FE[1]), -shift, tolerance=1e-5)
    expect_equal(unname(fit1$FE[2]), unname(fit0$FE[2]), tolerance=1e-5)
    expect_equal(unname(fit1$Sigma), unname(fit0$Sigma), tolerance=1e-5)

    # same property on the kinship (fitGeneticPLGlmm) path
    set.seed(1002)
    s <- simSibNB()
    gfit0 <- suppressWarnings(fitGLMM(X=s$X, Z=s$Z, y=s$y, offsets=rep(0, length(s$y)), Kin=s$K, geno.only=TRUE,
                                      random.levels=s$random.levels, REML=TRUE, glmm.control=ctrl, dispersion=10,
                                      solver="Fisher", dispersion.method="fixed"))
    gfit1 <- suppressWarnings(fitGLMM(X=s$X, Z=s$Z, y=s$y, offsets=rep(shift, length(s$y)), Kin=s$K, geno.only=TRUE,
                                      random.levels=s$random.levels, REML=TRUE, glmm.control=ctrl, dispersion=10,
                                      solver="Fisher", dispersion.method="fixed"))
    expect_true(gfit0$converged)
    expect_true(gfit1$converged)
    expect_equal(unname(gfit1$FE[1] - gfit0$FE[1]), -shift, tolerance=1e-5)
    expect_equal(unname(gfit1$FE[2]), unname(gfit0$FE[2]), tolerance=1e-5)
    expect_equal(unname(gfit1$Sigma), unname(gfit0$Sigma), tolerance=1e-5)
})

##### ------- (b) agreement with glmmTMB ------- #####
test_that("Fixed effects, variance and NB size agree with glmmTMB (nbinom2, offset, batch random effect)", {
    skip_if_not_installed("glmmTMB")
    set.seed(2002)
    for(r in seq_len(3)){
        d <- simBatchNB()
        df <- data.frame(y=d$y, x=d$X[, "x"], batch=d$batch, off=d$offsets)

        # NB size fixed at the truth in both fits
        tmb <- glmmTMB::glmmTMB(y ~ x + (1 | batch) + offset(off), family=glmmTMB::nbinom2, data=df,
                                start=list(betadisp=log(10)), map=list(betadisp=factor(NA)))
        fit <- suppressWarnings(fitGLMM(X=d$X, Z=d$Z, y=d$y, offsets=d$offsets, random.levels=d$random.levels,
                                        REML=FALSE, glmm.control=ctrl, dispersion=10, solver="Fisher",
                                        dispersion.method="fixed"))
        expect_true(fit$converged)
        expect_lt(max(abs(unname(fit$FE) - unname(glmmTMB::fixef(tmb)$cond))), 1e-2)
        expect_lt(abs(unname(fit$Sigma[1]) - unname(glmmTMB::VarCorr(tmb)$cond$batch[1])), 1e-2)

        # NB size estimated in both fits (Laplace marginal likelihood)
        tmbe <- glmmTMB::glmmTMB(y ~ x + (1 | batch) + offset(off), family=glmmTMB::nbinom2, data=df)
        fite <- suppressWarnings(fitGLMM(X=d$X, Z=d$Z, y=d$y, offsets=d$offsets, random.levels=d$random.levels,
                                         REML=FALSE, glmm.control=ctrl, dispersion=10, solver="Fisher",
                                         dispersion.method="laplace"))
        expect_true(fite$converged)
        expect_lt(max(abs(unname(fite$FE) - unname(glmmTMB::fixef(tmbe)$cond))), 1e-2)
        expect_lt(abs(fite$Dispersion/sigma(tmbe) - 1), 2e-2)
    }
})

test_that("The default REML estimate of the NB size agrees with glmmTMB and does not depend on its starting value", {
    set.seed(2003)
    d <- simBatchNB()
    fits <- lapply(c(0.5, 10, 1000), function(start){
        suppressWarnings(fitGLMM(X=d$X, Z=d$Z, y=d$y, offsets=d$offsets, random.levels=d$random.levels,
                                 REML=TRUE, glmm.control=ctrl, dispersion=start, solver="Fisher"))
    })
    expect_true(all(vapply(fits, function(f) f$converged, logical(1))))
    for(f in fits[-1]){
        expect_equal(f$Dispersion, fits[[1]]$Dispersion, tolerance=1e-3)
        expect_equal(unname(f$FE), unname(fits[[1]]$FE), tolerance=1e-4)
        expect_equal(unname(f$Sigma), unname(fits[[1]]$Sigma), tolerance=1e-3)
    }

    skip_if_not_installed("glmmTMB")
    df <- data.frame(y=d$y, x=d$X[, "x"], batch=d$batch, off=d$offsets)
    tmb <- glmmTMB::glmmTMB(y ~ x + (1 | batch) + offset(off), family=glmmTMB::nbinom2, data=df, REML=TRUE)
    expect_lt(max(abs(unname(fits[[1]]$FE) - unname(glmmTMB::fixef(tmb)$cond))), 2e-2)
    expect_lt(abs(unname(fits[[1]]$Sigma[1]) - unname(glmmTMB::VarCorr(tmb)$cond$batch[1])), 2e-2)
    # pseudo-likelihood and Laplace estimates differ slightly
    expect_lt(abs(fits[[1]]$Dispersion/sigma(tmb) - 1), 0.1)
})

test_that("The REML NB size falls back to Laplace when a random effect has independent observations", {
    set.seed(2004)
    d <- simBatchNB(n=40)
    Z <- diag(40)
    colnames(Z) <- paste0("Genetic", seq_len(40))
    args <- list(X=d$X, Z=Z, y=d$y, offsets=d$offsets, Kin=diag(40), geno.only=TRUE,
                 random.levels=list(Genetic=colnames(Z)), REML=TRUE, glmm.control=ctrl,
                 dispersion=10, solver="Fisher")
    w <- capture_warnings(fit <- do.call(fitGLMM, args))
    expect_true(any(grepl("independent observations", w)))
    fit.lap <- suppressWarnings(do.call(fitGLMM, c(args, list(dispersion.method="laplace"))))
    # the starting values of the Laplace search are random
    expect_equal(fit$Dispersion, fit.lap$Dispersion, tolerance=1e-2)
})

test_that("A random effect that is collinear with the fixed effects is an error, not a fit", {
    set.seed(2005)
    d <- simBatchNB()
    grp <- d$X[, "x"] + 1
    for(sv in c("Fisher", "HE", "HE-NNLS")){
        fit <- suppressWarnings(fitGLMM(X=d$X, Z=cbind(grp=grp), y=d$y, offsets=d$offsets,
                                        random.levels=list(grp=paste0("grp", 1:2)), REML=TRUE,
                                        glmm.control=ctrl, dispersion=10, solver=sv))
        expect_false(fit$converged, info=sv)
        expect_match(conditionMessage(fit$ERROR), "collinear with the fixed effects", info=sv)
    }
})

##### ------- (c) genetic variance component ------- #####
test_that("The genetic variance component is recovered on sibship data", {
    set.seed(3003)
    nrep <- 12
    truth <- 0.5
    est <- matrix(NA_real_, nrep, 7, dimnames=list(NULL, c("Fisher", "HE", "HE-NNLS", "Fisher-laplace",
                                                              "Fisher-reml", "HE-reml", "HE-NNLS-reml")))
    disp.fixed <- numeric(nrep)
    for(r in seq_len(nrep)){
        s <- simSibNB(sigma2.g=truth)
        for(sv in c("Fisher", "HE", "HE-NNLS")){
            fit <- suppressWarnings(fitGLMM(X=s$X, Z=s$Z, y=s$y, offsets=rep(0, length(s$y)), Kin=s$K,
                                            geno.only=TRUE, random.levels=s$random.levels, REML=TRUE,
                                            glmm.control=ctrl, dispersion=10, solver=sv,
                                            dispersion.method="fixed"))
            est[r, sv] <- unname(fit$Sigma[1])
            fit.reml <- suppressWarnings(fitGLMM(X=s$X, Z=s$Z, y=s$y, offsets=rep(0, length(s$y)), Kin=s$K,
                                                 geno.only=TRUE, random.levels=s$random.levels, REML=TRUE,
                                                 glmm.control=ctrl, dispersion=2, solver=sv))
            expect_true(fit.reml$converged, info=sv)
            est[r, paste0(sv, "-reml")] <- unname(fit.reml$Sigma[1])
            if(sv == "Fisher") disp.fixed[r] <- fit$Dispersion
        }
        fit <- suppressWarnings(fitGLMM(X=s$X, Z=s$Z, y=s$y, offsets=rep(0, length(s$y)), Kin=s$K,
                                        geno.only=TRUE, random.levels=s$random.levels, REML=TRUE,
                                        glmm.control=ctrl, dispersion=10, solver="Fisher",
                                        dispersion.method="laplace"))
        est[r, "Fisher-laplace"] <- unname(fit$Sigma[1])
    }

    # the dispersion is held at the input value when fixed
    expect_equal(disp.fixed, rep(10, nrep))
    # no collapse to the lower bound, and the mean is within 3 Monte Carlo SEs of the truth
    for(j in colnames(est)){
        expect_true(all(is.finite(est[, j])), info=j)
        expect_gt(median(est[, j]), 0.25)
        mc.se <- sd(est[, j])/sqrt(nrep)
        expect_lt(abs(mean(est[, j]) - truth), 3 * mc.se + 0.05)
    }
})

test_that("laplaceNBLogLik reduces to the NB log-likelihood without random effect variance", {
    set.seed(4004)
    d <- simBatchNB()
    full.Z <- miloR:::initializeFullZ(d$Z, d$random.levels)
    u_indices <- list(seq_len(ncol(full.Z)))
    beta <- c(log(0.02), 0.3)
    mu <- exp(d$offsets + d$X %*% beta)
    ll <- miloR:::laplaceNBLogLik(y=d$y, X=d$X, Z=full.Z, offsets=d$offsets, beta=beta,
                                  u=rep(0, ncol(full.Z)), sigma=1e-12, u_indices=u_indices, disp=10)
    expect_equal(ll, sum(dnbinom(d$y, size=10, mu=mu, log=TRUE)), tolerance=1e-6)
})

##### ------- testNhoods passes the effective library size ------- #####
test_that("testNhoods GLMM log fold changes are not biased by unequal numbers of cells per sample", {
    set.seed(5005)
    n.s <- 24
    n.nh <- 40
    n.b <- 6
    cond <- rep(c("A", "B"), each=n.s/2)
    batch <- rep(seq_len(n.b), length.out=n.s)
    # condition B samples have twice as many cells, and there is no differential abundance
    cells <- round(runif(n.s, 3000, 5000) * ifelse(cond == "B", 2, 1))
    b.eff <- matrix(rnorm(n.nh * n.b, 0, 0.3), n.nh)[, batch]
    mu <- exp(sweep(rnorm(n.nh, log(0.02), 0.3) + b.eff, 2, log(cells), "+"))
    counts <- matrix(rnbinom(length(mu), mu=mu, size=10), n.nh,
                     dimnames=list(seq_len(n.nh), paste0("S", seq_len(n.s))))

    sce <- SingleCellExperiment::SingleCellExperiment(
        assays=list(counts=matrix(0, 2, 2, dimnames=list(c("g1", "g2"), c("c1", "c2")))))
    mylo <- Milo(sce)
    SingleCellExperiment::reducedDim(mylo, "PCA") <- matrix(0, 2, 2)
    miloR::graph(mylo) <- igraph::make_ring(2)
    nhoodCounts(mylo) <- as(counts, "CsparseMatrix")
    meta <- data.frame(Condition=cond, Batch=paste0("b", batch), row.names=colnames(counts))

    res <- suppressMessages(suppressWarnings(
        testNhoods(mylo, design=~Condition + (1|Batch), design.df=meta, fdr.weighting="none",
                   glmm.solver="Fisher", cell.sizes=cells, force=TRUE)))
    expect_gt(mean(res$Converged), 0.9)
    # omitting the library size gives a bias of about log(2) = 0.69
    expect_lt(abs(mean(res$logFC)), 0.15)
    expect_gt(median(res$Batch_variance), 0.01)
})
