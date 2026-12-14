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

##### ------- kinship matrices that are not positive-definite ------- #####
# GCTA-type GRM: the diagonal and off-diagonal use different estimators, so a near-duplicate
# pair of individuals can give a small negative eigenvalue. Two groups with different allele frequencies.
simGRM <- function(n=60, n.snp=1000, n.discord=10){
    group <- rep(0:1, length.out=n)
    p0 <- runif(n.snp, 0.2, 0.5)
    p1 <- pmin(pmax(p0 + rnorm(n.snp, 0, 0.1), 0.1), 0.9)
    geno <- vapply(seq_len(n.snp), function(j) rbinom(n, 2, ifelse(group == 1, p1[j], p0[j])), numeric(n))
    # individual 3 is a duplicate of individual 1, apart from a few discordant genotypes
    geno[3, ] <- geno[1, ]
    geno[3, seq_len(n.discord)] <- 2 - geno[3, seq_len(n.discord)]

    freq <- colMeans(geno)/2
    h <- 2 * freq * (1 - freq)
    std <- sweep(sweep(geno, 2, 2 * freq), 2, sqrt(h), "/")
    K <- tcrossprod(std)/n.snp
    diag(K) <- 1 + colMeans((t(geno)^2 - (1 + 2 * freq) * t(geno) + 2 * freq^2)/h)
    dimnames(K) <- list(paste0("ind", seq_len(n)), paste0("ind", seq_len(n)))
    list(K=K, group=group)
}

# shift one eigenvalue of a kinship matrix to a given value
setMinEigen <- function(K, value){
    e <- eigen(K, symmetric=TRUE)
    e$values[length(e$values)] <- value
    out <- e$vectors %*% (e$values * t(e$vectors))
    out <- (out + t(out))/2
    dimnames(out) <- dimnames(K)
    out
}

test_that("kinshipRoot keeps positive-definite matrices, adjusts small negative eigenvalues and rejects indefinite matrices", {
    set.seed(6006)
    K <- simGRM()$K
    K.pd <- setMinEigen(K, 0.01)
    expect_silent(pd <- miloR:::kinshipRoot(K.pd))
    expect_identical(pd$K, K.pd)
    expect_identical(pd$L, t(chol(K.pd)))

    K.neg <- setMinEigen(K, -0.006)
    expect_message(adj <- miloR:::kinshipRoot(K.neg), "1 small negative eigenvalue")
    expect_equal(unname(tcrossprod(adj$L)), unname(adj$K), tolerance=1e-10)
    expect_gt(min(eigen(adj$K, symmetric=TRUE)$values), -1e-10)
    # the adjustment is no larger than the eigenvalue that was removed
    expect_lt(max(abs(adj$K - K.neg)), 0.006 + 1e-10)
    # a matrix that has been adjusted already is not reported again
    expect_silent(miloR:::kinshipRoot(adj$K))

    expect_error(miloR:::kinshipRoot(setMinEigen(K, -0.5)), "not positive semi-definite")
    K.asym <- K.neg
    K.asym[1, 2] <- K.asym[1, 2] + 0.1
    expect_error(miloR:::kinshipRoot(K.asym), "not symmetric")
    K.na <- K.pd
    K.na[1, 2] <- NA
    expect_error(miloR:::kinshipRoot(K.na), "NA values")
})

test_that("fitGLMM accepts a GRM with a small negative eigenvalue", {
    set.seed(6007)
    n <- 60
    K.neg <- setMinEigen(simGRM(n)$K, -0.006)
    K.pos <- setMinEigen(K.neg, 1e-6)
    X <- cbind(Intercept=1, x=rbinom(n, 1, 0.4))
    y <- rnbinom(n, mu=exp(log(50) + drop(t(chol(K.pos)) %*% rnorm(n, 0, 0.7))), size=10)
    batch <- matrix(rep_len(1:5, n), ncol=1, dimnames=list(NULL, "batch"))
    Z <- diag(n)
    colnames(Z) <- paste0("Genetic", seq_len(n))
    for(geno.only in c(TRUE, FALSE)){
        if(geno.only){
            re <- list(Z=Z, random.levels=list(Genetic=colnames(Z)))
        } else{
            re <- list(Z=batch, random.levels=list(batch=paste0("batch", 1:5)))
        }
        args <- c(re, list(X=X, y=y, offsets=rep(0, n), geno.only=geno.only, REML=TRUE,
                           glmm.control=ctrl, dispersion=10, solver="Fisher"))
        expect_message(fit.neg <- suppressWarnings(do.call(fitGLMM, c(args, list(Kin=K.neg)))), "setting to 0")
        fit.pos <- suppressWarnings(do.call(fitGLMM, c(args, list(Kin=K.pos))))
        expect_true(fit.neg$converged)
        # same model as with the eigenvalue just above 0
        expect_equal(unname(fit.neg$FE), unname(fit.pos$FE), tolerance=1e-3)
        expect_equal(unname(fit.neg$SE), unname(fit.pos$SE), tolerance=1e-3)
        expect_error(suppressWarnings(do.call(fitGLMM, c(args, list(Kin=setMinEigen(K.neg, -0.5))))),
                     "not positive semi-definite")
    }
})

##### ------- null calibration with permuted genotypes ------- #####
test_that("Genotype effects are calibrated when genotypes are permuted within groups", {
    set.seed(7007)
    n <- 60
    n.nh <- 10
    n.perm <- 20
    grm <- simGRM(n)
    K <- setMinEigen(grm$K, -0.006)
    L <- miloR:::kinshipRoot(setMinEigen(K, 0))$L
    Z <- diag(n)
    colnames(Z) <- paste0("Genetic", seq_len(n))

    res <- NULL
    for(h in seq_len(n.nh)){
        # overdispersed counts: genetic variance 0.5 and NB size 5
        y <- rnbinom(n, mu=exp(log(50) + 0.5 * grm$group + drop(L %*% rnorm(n, 0, sqrt(0.5)))), size=5)
        for(r in seq_len(n.perm)){
            g <- rbinom(n, 2, ifelse(grm$group == 1, 0.4, 0.2))
            for(k in 0:1){
                g[grm$group == k] <- sample(g[grm$group == k])
            }
            fit <- suppressMessages(suppressWarnings(
                fitGLMM(X=cbind(Intercept=1, group=grm$group, snp=g), Z=Z, y=y, offsets=rep(0, n), Kin=K,
                        geno.only=TRUE, random.levels=list(Genetic=colnames(Z)), REML=TRUE,
                        glmm.control=ctrl, dispersion=5, solver="Fisher")))
            res <- rbind(res, c(z=unname(fit$FE[3]/fit$SE[3]), p=fit$PVALS[3], conv=fit$converged))
        }
    }

    # limits from the sampling error of 200 null tests, not from the observed values:
    # the RMS of z has SE 0.05, and 10 tests with P < 0.05 are expected (99% binomial range 3 to 19)
    expect_gt(mean(res[, "conv"]), 0.95)
    expect_true(all(is.finite(res[, "z"])))
    z.rms <- sqrt(mean(res[, "z"]^2))
    expect_gt(z.rms, 0.8)
    expect_lt(z.rms, 1.2)
    n.sig <- sum(res[, "p"] < 0.05)
    expect_gte(n.sig, 2)
    expect_lte(n.sig, 20)
})

##### ------- testNhoods with a kinship matrix ------- #####
simKinshipMilo <- function(n=60, n.nh=5){
    grm <- simGRM(n)
    K <- setMinEigen(grm$K, -0.006)
    L <- miloR:::kinshipRoot(setMinEigen(K, 0))$L
    cells <- round(runif(n, 2000, 6000))
    counts <- t(vapply(seq_len(n.nh), function(h){
        rnbinom(n, mu=0.02 * cells * exp(drop(L %*% rnorm(n, 0, 0.6))), size=8)
    }, numeric(n)))
    dimnames(counts) <- list(seq_len(n.nh), rownames(K))

    sce <- SingleCellExperiment::SingleCellExperiment(
        assays=list(counts=matrix(0, 2, 2, dimnames=list(c("g1", "g2"), c("c1", "c2")))))
    mylo <- Milo(sce)
    SingleCellExperiment::reducedDim(mylo, "PCA") <- matrix(0, 2, 2)
    miloR::graph(mylo) <- igraph::make_ring(2)
    nhoodCounts(mylo) <- as(counts, "CsparseMatrix")
    meta <- data.frame(Group=grm$group, SNP=rbinom(n, 2, 0.3), Batch=paste0("b", rep_len(1:5, n)),
                       row.names=rownames(K))
    list(mylo=mylo, K=K, cells=cells, meta=meta)
}

test_that("testNhoods with a kinship matrix uses a fixed intercept, whatever the value of intercept.type", {
    set.seed(8008)
    n.nh <- 5
    sim <- simKinshipMilo(n.nh=n.nh)
    mylo <- sim$mylo
    K <- sim$K
    cells <- sim$cells
    meta <- sim$meta

    for(design in c(~Group + SNP, ~Group + SNP + (1|Batch))){
        run <- function(...){
            msgs <- capture_messages(res <- suppressWarnings(
                testNhoods(mylo, design=design, design.df=meta, kinship=K, fdr.weighting="none",
                           glmm.solver="Fisher", cell.sizes=cells, ...)))
            list(res=res, msgs=msgs)
        }
        default <- run()
        fixed <- run(intercept.type="fixed")
        random <- run(intercept.type="random")

        expect_equal(nrow(default$res), n.nh)
        expect_true(all(default$res$Converged))
        expect_equal(default$res, fixed$res)
        expect_equal(random$res, fixed$res)
        expect_true(any(grepl("intercept.type='fixed'", random$msgs, fixed=TRUE)))
        expect_false(any(grepl("intercept.type='fixed'", default$msgs, fixed=TRUE)))
        # the kinship matrix is adjusted once, not for every nhood
        expect_equal(sum(grepl("small negative eigenvalue", default$msgs)), 1)
    }
})

test_that("testNhoods matches the kinship matrix to the samples by name", {
    set.seed(8009)
    sim <- simKinshipMilo()
    K <- sim$K
    n <- nrow(K)
    run <- function(kinship, design=~Group + SNP, meta=sim$meta, mylo=sim$mylo, cells=sim$cells){
        suppressMessages(testNhoods(mylo, design=design, design.df=meta, kinship=kinship, fdr.weighting="none",
                                    glmm.solver="Fisher", cell.sizes=cells))
    }
    ord <- rev(seq_len(n))

    for(design in c(~Group + SNP, ~Group + SNP + (1|Batch))){
        ref <- run(K, design)
        expect_error(run(K[ord, ord], design), "same samples in a different order")
        K.other <- K
        rownames(K.other)[1:2] <- colnames(K.other)[1:2] <- c("a", "b")
        expect_error(run(K.other, design), "2 of 60 samples are not in kinship")
        expect_error(run(K[-1, -1], design), "one row and column per row of design.df")
        expect_error(run(K[ord, ], design), "Row names and column names of kinship are different")
        expect_warning(no.names <- run(unname(K), design), "kinship has no row or column names")
        expect_equal(no.names, ref)

        # design.df and kinship in the same order, but not the order of the counts: the kinship
        # matrix has to be reordered with the design
        expect_warning(reordered <- run(K[ord, ord], design, meta=sim$meta[ord, ]), "Reordering")
        expect_equal(reordered, ref, tolerance=1e-4)
    }
})

##### ------- repeated fits ------- #####
test_that("Repeated fits of the same data are identical", {
    # steps of invertPseudoVar that depend on each other were run in parallel: only builds with OpenMP can fail this
    set.seed(8008)
    d <- simBatchNB()
    s <- simSibNB()
    fitBatch <- function(i) suppressWarnings(
        fitGLMM(X=d$X, Z=d$Z, y=d$y, offsets=d$offsets, random.levels=d$random.levels, REML=TRUE,
                glmm.control=ctrl, dispersion=10, solver="Fisher"))[c("FE", "SE", "Sigma", "Dispersion", "Iters")]
    fitKin <- function(i) suppressWarnings(
        fitGLMM(X=s$X, Z=s$Z, y=s$y, offsets=rep(0, length(s$y)), Kin=s$K, geno.only=TRUE, random.levels=s$random.levels,
                REML=TRUE, glmm.control=ctrl, dispersion=10, solver="Fisher"))[c("FE", "SE", "Sigma", "Dispersion", "Iters")]
    expect_length(unique(lapply(seq_len(20), fitBatch)), 1)
    expect_length(unique(lapply(seq_len(5), fitKin)), 1)
})
