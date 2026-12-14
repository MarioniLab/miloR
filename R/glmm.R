#' Perform differential abundance testing using a NB-generalised linear mixed model
#'
#' This function will perform DA testing per-nhood using a negative binomial generalised linear mixed model
#' @param X A matrix containing the fixed effects of the model.
#' @param Z A matrix containing the random effects of the model.
#' @param y A matrix containing the observed phenotype over each neighborhood.
#' @param offsets A vector containing the (log) offsets to apply normalisation for different numbers of cells across samples.
#' @param init.theta A column vector (m X 1 matrix) of initial estimates of fixed and random effect coefficients
#' @param Kin A n x n covariance matrix to explicitly model variation between observations
#' (e.g. a kinship or genetic relationship matrix). Small negative eigenvalues, down to -0.1 times the mean diagonal of
#' \code{Kin}, are set to 0 with a message; anything more negative is an error.
#' @param REML A logical value denoting whether REML (Restricted Maximum Likelihood) should be run. Default is TRUE.
#' @param random.levels A list describing the random effects of the model, and for each, the different unique levels.
#' @param glmm.control A list containing parameter values specifying the theta tolerance of the model, the maximum number of iterations to be run,
#' initial parameter values for the fixed (init.beta) and random effects (init.u), and glmm solver (see details).
#' @param dispersion A scalar value for the dispersion of the negative binomial, given as the NB size parameter
#' (\code{Var = mu + mu^2/dispersion}), i.e. 1/edgeR dispersion. The starting value when
#' \code{dispersion.method="reml"}, the value used when \code{dispersion.method="fixed"}, and ignored when
#' \code{dispersion.method="laplace"}.
#' @param dispersion.method A character scalar, how the NB size is estimated: \emph{reml} (default), \emph{laplace} or
#' \emph{fixed}. With \emph{reml}, 1/size is estimated as an additional variance component, in the same iterations as
#' the random effect variances (by ML if \code{REML=FALSE}). With \emph{laplace} the size maximises the Laplace
#' approximation to the marginal likelihood, which refits the model for each value tried and is several times slower.
#' With \emph{fixed} it is kept at \code{dispersion}; a value estimated without the random effects in the model (e.g.
#' from edgeR) absorbs random effect variance. If a random effect has one independent level per observation, as with
#' \code{intercept.type="random"}, \emph{reml} cannot separate it from the overdispersion and \emph{laplace} is used.
#' @param dispersion.interval A numeric vector of length 2 giving the lower and upper bounds for the NB size when it is
#' estimated. An estimate at the upper bound means no overdispersion beyond the Poisson was detected.
#' @param geno.only A logical value that flags the model to use either just the \code{matrix} `Kin` or the supplied random effects.
#' @param solver a character value that determines which optimisation algorithm is used for the variance components. Must be either
#' HE (Haseman-Elston regression) or Fisher (Fisher scoring).
#' @param intercept.type A character scalar, either \emph{fixed} or \emph{random} that sets the type of the global
#' intercept variable in the model. This only applies to the GLMM case where additional random effects variables are
#' already included. Setting \code{intercept.type="fixed"} or \code{intercept.type="random"} will require the user to
#' test their model for failures with each. In the case of using a kinship matrix, \code{intercept.type="fixed"} is
#' set automatically.
#'
#' @details
#' This function runs a negative binomial generalised linear mixed effects model. If mixed effects are detected in testNhoods,
#' this function is run to solve the model. The solver defaults to the \emph{Fisher} optimiser, and in the case of negative variance estimates
#' it will switch to the non-negative least squares (NNLS) Haseman-Elston solver. This behaviour can be pre-set by passing
#' \code{glmm.control$solver="HE"} for Haseman-Elston regression, which is the recommended solver when a covariance matrix is provided,
#' or \code{glmm.control$solver="HE-NNLS"} which is the constrained HE optimisation algorithm.
#'
#' @return  A list containing the GLMM output, including inference results. The list elements are as follows:
#' \describe{
#' \item{\code{FE}:}{\code{numeric} vector of fixed effect parameter estimates.}
#' \item{\code{RE}:}{\code{list} of the same length as the number of random effect variables. Each slot contains the best
#' linear unbiased predictors (BLUPs) for the levels of the corresponding RE variable.}
#' \item{\code{Sigma:}}{\code{numeric} vector of variance component estimates, 1 per random effect variable.}
#' \item{\code{converged:}}{\code{logical} scalar of whether the model has reached the convergence tolerance or not.}
#' \item{\code{Iters:}}{\code{numeric} scalar with the number of iterations that the model ran for. Is strictly <= \code{max.iter}.}
#' \item{\code{Dispersion:}}{\code{numeric} scalar of the dispersion estimate computed off-line}
#' \item{\code{Hessian:}}{\code{matrix} of 2nd derivative elements from the fixed and random effect parameter inference.}
#' \item{\code{SE:}}{\code{matrix} of standard error estimates, derived from the hessian, i.e. the square roots of the diagonal elements.}
#' \item{\code{t:}}{\code{numeric} vector containing the compute t-score for each fixed effect variable.}
#' \item{\code{COEFF:}}{\code{matrix} containing the coefficient matrix from the mixed model equations.}
#' \item{\code{P:}}{\code{matrix} containing the elements of the REML projection matrix.}
#' \item{\code{Vpartial:}}{\code{list} containing the partial derivatives of the (pseudo)variance matrix with respect to each variance
#' component.}
#' \item{\code{Ginv:}}{\code{matrix} of the inverse variance components broadcast to the full Z matrix.}
#' \item{\code{Vsinv:}}{\code{matrix} of the inverse pseudovariance.}
#' \item{\code{Winv:}}{\code{matrix} of the inverse elements of W = D^-1 V D^-1}
#' \item{\code{VCOV:}}{\code{matrix} of the variance-covariance for all model fixed and random effect variable parameter estimates.
#' This is required to compute the degrees of freedom for the fixed effect parameter inference.}
#' \item{\code{DF:}}{\code{numeric} vector of the number of inferred degrees of freedom. For details see \link{Satterthwaite_df}.}
#' \item{\code{PVALS:}}{\code{numeric} vector of the compute p-values from a t-distribution with the inferred number of degrees of
#' freedom.}
#' \item{\code{ERROR:}}{\code{list} containing Rcpp error messages - used for internal checking.}
#' }
#' @author Mike Morgan
#'
#' @examples
#' data(sim_nbglmm)
#' random.levels <- list("RE1"=paste("RE1", levels(as.factor(sim_nbglmm$RE1)), sep="_"),
#'                       "RE2"=paste("RE2", levels(as.factor(sim_nbglmm$RE2)), sep="_"))
#' X <- as.matrix(data.frame("Intercept"=rep(1, nrow(sim_nbglmm)), "FE2"=as.numeric(sim_nbglmm$FE2)))
#' Z <- as.matrix(data.frame("RE1"=paste("RE1", as.numeric(sim_nbglmm$RE1), sep="_"),
#'                           "RE2"=paste("RE2", as.numeric(sim_nbglmm$RE2), sep="_")))
#' y <- sim_nbglmm$Mean.Count
#' dispersion <- 0.5
#'
#' glmm.control <- glmmControl.defaults()
#' glmm.control$theta.tol <- 1e-6
#' glmm.control$max.iter <- 15
#' model.list <- fitGLMM(X=X, Z=Z, y=y, offsets=rep(0, nrow(X)), random.levels=random.levels,
#'                       REML = TRUE, glmm.control=glmm.control, dispersion=dispersion, solver="Fisher")
#' model.list
#'
#' @name fitGLMM
#'
#' @importMethodsFrom Matrix %*%
#' @importFrom Matrix Matrix solve crossprod kronecker chol
#' @importFrom stats runif var optimize
#' @importFrom BiocParallel bpstopOnError
#' @export
fitGLMM <- function(X, Z, y, offsets, init.theta=NULL, Kin=NULL,
                    random.levels=NULL, REML=FALSE,
                    glmm.control=list(theta.tol=1e-6, max.iter=100,
                                      init.sigma=NULL, init.beta=NULL,
                                      init.u=NULL, solver=NULL),
                    dispersion = 1, geno.only=FALSE,
                    intercept.type="fixed",
                    solver=NULL, dispersion.method=c("reml", "laplace", "fixed"),
                    dispersion.interval=c(1e-2, 1e4)){

    dispersion.method <- match.arg(dispersion.method)

    if(!is.null(solver)){
        glmm.control$solver <- solver
    }

    if(!glmm.control$solver %in% c("HE", "Fisher", "HE-NNLS")){
        stop(glmm.control$solver, " not recognised - must be HE, HE-NNLS or Fisher")
    }

    # model components
    # X - fixed effects model matrix
    # Z - random effects model matrix
    # y - observed phenotype

    # check all dimensions conform
    if(nrow(X) != nrow(Z) | nrow(X) != length(y)){
        stop("Dimensions of y, X and Z are discordant. y: ", length(y), "x1, X:",
             nrow(X), "x", ncol(X), ", Z:", nrow(Z), "x", ncol(Z))
    }

    theta.conv <- glmm.control[["theta.tol"]] # convergence for the parameters
    max.hit <- glmm.control[["max.iter"]]

    # covariance matrix dimensions; checked before the offsets are used below
    if(!is.null(Kin)){
        # Kin must be nXn
        if(nrow(Kin) != ncol(Kin)){
            stop("Input covariance matrix is not square: ", nrow(Kin), "x", ncol(Kin))
        }

        if(isFALSE(geno.only) & nrow(Kin) != nrow(Z)){
            stop("Input covariance matrix and Z design matrix are discordant: ",
                 nrow(Z), "x", ncol(Z), ", ", nrow(Kin), "x", ncol(Kin))
        }

        Kin.list <- kinshipRoot(Kin)
        Kin <- Kin.list$K
        Kin.root <- Kin.list$L
    }

    if(length(offsets) != length(y)){
        stop("Length of offsets (", length(offsets), ") and y (", length(y), ") are discordant")
    }

    if(any(is.infinite(offsets))){
        stop("Infinite values in initial estimates - reconsider model (infinite offsets)")
    }

    # OLS for the betas is usually a good starting point for NR
    # the offsets are part of the linear predictor, so remove them from the response
    log.y.off <- log(y + 1) - offsets
    if(is.null(glmm.control[["init.beta"]])){
        curr_beta <- solve((t(X) %*% X)) %*% t(X) %*% log.y.off
    } else{
        curr_beta = matrix(glmm.control[["init.beta"]], ncol=1)
    }
    rownames(curr_beta) <- colnames(X)

    if(isFALSE(geno.only) & !is.null(Kin)){
        # create full Z with expanded random effect levels
        # add a residual variance parameter
        full.Z <- initializeFullZ(Z=Z, cluster_levels=random.levels)
        # random.levels <- c(random.levels, list("Residual"=rownames(Z)))

        if(is.null(glmm.control[["init.u"]])){
            curr_u <- matrix(runif(ncol(full.Z), 0, 1), ncol=1)
        } else{
            curr_u <- matrix(glmm.control[["init.u"]], ncol=1)
        }
        rownames(curr_u) <- colnames(full.Z)

        # compute sample variances of the us
        if(is.null(glmm.control[["init.sigma"]])){
            # based on Demidenko (2013):
            # Dk = (Z_ij^T Z_ij *kron* Z_ij^T Z_ij)^-1 X vec(sum(Z_ij^T (e0 e0^t)/sigma_0 - In)Z_ij)
            # e_0 = Y- X\beta
            # Z_ij are the j columns of random effect variable i

            e0 <- log.y.off - (X %*% curr_beta)
            sig0 <- ((t(e0) %*% e0)/nrow(X))[1, 1] # this should be a scalar
            eyeN <- matrix(0L, ncol=nrow(X), nrow=nrow(X))
            diag(eyeN) <- 1
            errMat <- (e0 %*% t(e0))/sig0 - eyeN

            curr_sigma.vec <- sapply(random.levels, FUN=function(lvls, bigZ, errVec){
                ijZ <- bigZ[, lvls]
                lhs <- c()
                rhs <- c()
                for(q in seq_len(ncol(ijZ))){
                    # this is a 1x1 matrix
                    lhs <- c(lhs, (1/(kronecker((t(ijZ[, q, drop=FALSE]) %*% ijZ[, q, drop=FALSE]),
                                                (t(ijZ[, q, drop=FALSE]) %*% ijZ[, q, drop=FALSE]))))[1, 1])
                    rhs <- c(rhs, (t(ijZ[, q, drop=FALSE]) %*% errVec %*% ijZ[, q, drop=FALSE])[1, 1])
                }

                return(sum(lhs) * sum(rhs))
            }, bigZ=full.Z, errVec=errMat)


            curr_sigma <- Matrix(abs(curr_sigma.vec), ncol=1, sparse=TRUE)

        } else{
            curr_sigma <- Matrix(glmm.control[["init.sigma"]], ncol=1, sparse=TRUE)
        }

        rownames(curr_sigma) <- names(random.levels)

        ## add the genetic components
        ## augment Z with I
        ## Use K=LD^1/2(LD^1/2)^T instead of ZZ^T for GRM
        ## chol return L^T
        ## or the symmetric square root if K is positive semi-definite - see kinshipRoot
        geno.I <- Kin.root
        # geno.I <- diag(nrow(full.Z))
        colnames(geno.I) <- paste0("CovarMat", seq_len(ncol(geno.I)))
        full.Z <- do.call(cbind, list(full.Z, geno.I))

        # add a genetic variance component
        sigma_g <- Matrix(runif(1, 0, 1), ncol=1, nrow=1, sparse=TRUE)
        rownames(sigma_g) <- "CovarMat"
        curr_sigma <- do.call(rbind, list(curr_sigma, sigma_g))

        # add genetic BLUPs
        g_u <- matrix(runif(nrow(full.Z), 0, 1), ncol=1)
        rownames(g_u) <- colnames(geno.I)
        curr_u <- do.call(rbind, list(curr_u, g_u))

        random.levels <- c(random.levels, list("CovarMat"=colnames(geno.I)))

        #compute variance-covariance matrix G
        curr_G <- initialiseG(cluster_levels=random.levels, sigmas=curr_sigma, Kin=Kin)
    } else if(isTRUE(geno.only) & !is.null(Kin)){
        # if we only have a GRM then Z _is_ full.Z?
        # full.Z <- initializeFullZ(Z, cluster_levels=random.levels)
        ## Use K=LD^1/2(LD^1/2)^T instead of ZZ^T for GRM
        ## chol return L^T
        ## or the symmetric square root if K is positive semi-definite - see kinshipRoot
        full.Z <- Kin.root
        # full.Z <- Z
        # should this be the matrix R?
        colnames(full.Z) <- paste0(names(random.levels), seq_len(ncol(full.Z)))

        # random value initiation from runif
        if(is.null(glmm.control[["init.u"]])){
            curr_u <- matrix(runif(ncol(full.Z), 0, 1), ncol=1)
        } else{
            curr_u <- matrix(glmm.control[["init.u"]], ncol=1)
        }
        rownames(curr_u) <- colnames(full.Z)

        # compute sample variances of the us
        if(is.null(glmm.control[["init.sigma"]])){
            # based on Demidenko (2013):
            # Dk = (Z_ij^T Z_ij *kron* Z_ij^T Z_ij)^-1 X vec(sum(Z_ij^T (e0 e0^t)/sigma_0 - In)Z_ij)
            # e_0 = Y- X\beta
            # Z_ij are the j columns of random effect variable i

            e0 <- log.y.off - (X %*% curr_beta)
            sig0 <- ((t(e0) %*% e0)/nrow(X))[1, 1] # this should be a scalar
            eyeN <- matrix(0L, ncol=nrow(X), nrow=nrow(X))
            diag(eyeN) <- 1
            errMat <- (e0 %*% t(e0))/sig0 - eyeN

            # only one random effect in this
            curr_sigma.vec <- sapply(random.levels, FUN=function(lvls, bigZ, errVec){
                ijZ <- bigZ[, lvls]
                lhs <- c()
                rhs <- c()
                for(q in seq_len(ncol(ijZ))){
                    # this is a 1x1 matrix
                    lhs <- c(lhs, (1/(kronecker((t(ijZ[, q, drop=FALSE]) %*% ijZ[, q, drop=FALSE]),
                                                (t(ijZ[, q, drop=FALSE]) %*% ijZ[, q, drop=FALSE]))))[1, 1])
                    rhs <- c(rhs, (t(ijZ[, q, drop=FALSE]) %*% errVec %*% ijZ[, q, drop=FALSE])[1, 1])
                }

                return(sum(lhs) * sum(rhs))
            }, bigZ=full.Z, errVec=errMat)

            curr_sigma <- Matrix(abs(curr_sigma.vec), ncol=1, sparse=TRUE)
            # curr_sigma = Matrix(rep(var(y)/(ncol(Z) + 2), length(random.levels)), ncol=1, sparse=TRUE) # split evenly
            # curr_sigma <- Matrix(runif(length(random.levels), 0, 1), ncol=1, sparse = TRUE)
        } else{
            curr_sigma <- Matrix(glmm.control[["init.sigma"]], ncol=1, sparse=TRUE)
        }

        rownames(curr_sigma) <- names(random.levels)

        #compute variance-covariance matrix G
        curr_G <- initialiseG(cluster_levels=random.levels, sigmas=curr_sigma, Kin=Kin)
    } else if(is.null(Kin)){
        # create full Z with expanded random effect levels
        full.Z <- initializeFullZ(Z=Z, cluster_levels=random.levels)
        # random.levels <- c(random.levels, list("Residual"=rownames(Z)))

        # random value initiation from runif
        if(is.null(glmm.control[["init.u"]])){
            curr_u <- matrix(runif(ncol(full.Z), 0, 1), ncol=1)
        } else{
            curr_u <- matrix(glmm.control[["init.u"]], ncol=1)
        }
        rownames(curr_u) <- colnames(full.Z)

        # compute sample variances of the us
        if(is.null(glmm.control[["init.sigma"]])){
            # random sigma or split variance across them?
            # based on Demidenko (2013):
            # Dk = (Z_ij^T Z_ij *kron* Z_ij^T Z_ij)^-1 X vec(sum(Z_ij^T (e0 e0^t)/sigma_0 - In)Z_ij)
            # e_0 = Y- X\beta
            # Z_ij are the j columns of random effect variable i

            e0 <- log.y.off - (X %*% curr_beta)
            sig0 <- ((t(e0) %*% e0)/nrow(X))[1, 1] # this should be a scalar
            eyeN <- matrix(0L, ncol=nrow(X), nrow=nrow(X))
            diag(eyeN) <- 1
            errMat <- (e0 %*% t(e0))/sig0 - eyeN

            if(intercept.type == "random"){
                exp.levels <- random.levels
                exp.levels <- exp.levels[!grepl(exp.levels, pattern="residual")]
            } else{
                exp.levels <- random.levels
            }

            curr_sigma.vec <- sapply(exp.levels, FUN=function(lvls, bigZ, errVec){
                ijZ <- bigZ[, lvls]
                lhs <- c()
                rhs <- c()
                for(q in seq_len(ncol(ijZ))){
                    # this is a 1x1 matrix
                    lhs <- c(lhs, (1/(kronecker((t(ijZ[, q, drop=FALSE]) %*% ijZ[, q, drop=FALSE]),
                                                (t(ijZ[, q, drop=FALSE]) %*% ijZ[, q, drop=FALSE]))))[1, 1])
                    rhs <- c(rhs, (t(ijZ[, q, drop=FALSE]) %*% errVec %*% ijZ[, q, drop=FALSE])[1, 1])
                }

                return(sum(lhs) * sum(rhs))
            }, bigZ=full.Z, errVec=errMat)

            # add the residual variance
            if(intercept.type == "random"){
                res.var <- abs(sig0 - sum(curr_sigma.vec))
                curr_sigma.vec <- c(curr_sigma.vec, res.var)
            }

            curr_sigma <- Matrix(abs(curr_sigma.vec), ncol=1, sparse=TRUE)
            # curr_sigma = Matrix(rep(var(y)/(ncol(Z) + 2), ncol(Z)), ncol=1, sparse=TRUE) # split evenly
            # curr_sigma <- Matrix(runif(ncol(Z), 0, 1), ncol=1, sparse = TRUE)
        } else{
            curr_sigma <- Matrix(glmm.control[["init.sigma"]], ncol=1, sparse=TRUE)
        }
        rownames(curr_sigma) <- colnames(Z)

        #compute variance-covariance matrix G
        curr_G <- initialiseG(cluster_levels=random.levels, sigmas=curr_sigma)
    }

    # create a single variable for the thetas
    curr_theta <- do.call(rbind, list(curr_beta, curr_u))
    if(nrow(curr_theta) != sum(c(ncol(X), ncol(full.Z)))){
        stop("Number of parameters does not match columns of X and Z")
    }

    #compute mu.vec using inverse link function
    mu.vec <- exp(offsets + (X %*% curr_beta) + (full.Z %*% curr_u))
    if(any(is.infinite(mu.vec))){
        stop("Infinite values in initial estimates - reconsider model")
    }

    if(isTRUE(any(is.na(mu.vec[, 1])))){
        if(isTRUE(any(is.na(offsets)))){
            stop("NA values in offsets - remove these samples before re-running model")
        } else{
            stop("NAs values in initial estimates - remove these samples before re-running model")
        }
    }

    # be careful here as the colnames of full.Z might match multiple RE levels <- big source of bugs!!!
    u_indices <- sapply(seq_along(names(random.levels)),
                        FUN=function(RX) {
                            which(colnames(full.Z) %in% random.levels[[RX]])
                        }, simplify=FALSE)

    if(sum(unlist(lapply(u_indices, length))) != ncol(full.Z)){
        stop("Non-unique column names in Z - please ensure these are unique")
    }

    # flatten column matrices to vectors
    mu.vec <- mu.vec[, 1]
    curr_beta <- curr_beta[, 1]

    curr_sigma <- curr_sigma[, 1]
    curr_u <- curr_u[, 1]
    curr_theta <- curr_theta[, 1]

    fail.list <- function(err){
        return(list("FE"=NA, "RE"=NA, "Sigma"=NA,
                    "converged"=FALSE, "Iters"=NA, "Dispersion"=NA,
                    "Hessian"=NA, "SE"=NA, "t"=NA, "PSVAR"=NA,
                    "COEFF"=NA, "P"=NA, "Vpartial"=NA, "Ginv"=NA,
                    "Vsinv"=NA, "Winv"=NA, "VCOV"=NA, "LOGLIHOOD"=NA,
                    "DF"=NA, "PVALS"=NA,
                    "ERROR"=err))
    }

    # fit the model with NB size disp, held fixed or (est.disp=TRUE) used as the starting value;
    # start = list(beta, u, sigma) replaces the default starting values
    runPLGlmm <- function(disp, start=NULL, est.disp=FALSE){
        s.beta <- curr_beta
        s.u <- curr_u
        s.sigma <- curr_sigma
        s.G <- as.matrix(curr_G)
        s.mu <- mu.vec
        if(!is.null(start)){
            s.beta <- as.vector(start$beta)
            s.u <- as.vector(start$u)
            s.sigma <- pmax(as.vector(start$sigma), 1e-8)
            g.diag <- numeric(ncol(full.Z))
            for(k in seq_along(u_indices)){
                g.diag[u_indices[[k]]] <- s.sigma[k]
            }
            s.G <- diag(g.diag, ncol(full.Z))
            s.mu <- as.vector(exp(offsets + (X %*% s.beta) + (full.Z %*% s.u)))
        }
        s.theta <- c(s.beta, s.u)

        if(is.null(Kin)){
            tryCatch(fitPLGlmm(Z=full.Z, X=X, muvec=s.mu, offsets=offsets, curr_beta=s.beta,
                               curr_theta=s.theta, curr_u=s.u, curr_sigma=s.sigma,
                               curr_G=s.G, y=y, u_indices=u_indices, theta_conv=theta.conv, rlevels=random.levels,
                               curr_disp=disp, REML=REML, maxit=max.hit, solver=glmm.control$solver, vardist="NB",
                               est_disp=est.disp, disp_min=dispersion.interval[1], disp_max=dispersion.interval[2]),
                     error=fail.list)
        } else{
            tryCatch(fitGeneticPLGlmm(Z=full.Z, X=X, K=as.matrix(Kin), offsets=offsets,
                                      muvec=s.mu, curr_beta=s.beta,
                                      curr_theta=s.theta, curr_u=s.u, curr_sigma=s.sigma,
                                      curr_G=s.G, y=y, u_indices=u_indices, theta_conv=theta.conv, rlevels=random.levels,
                                      curr_disp=disp, REML=REML, maxit=max.hit, solver=glmm.control$solver, vardist="NB",
                                      est_disp=est.disp, disp_min=dispersion.interval[1], disp_max=dispersion.interval[2]),
                     error=fail.list)
        }
    }

    if(dispersion.method == "reml"){
        # a random effect with one independent level per observation has the same covariance as the
        # NB overdispersion, so the two cannot be separated on the pseudo-likelihood scale
        confounded <- vapply(u_indices, FUN=function(ix){
            ZZt <- tcrossprod(as.matrix(full.Z[, ix, drop=FALSE]))
            max(abs(ZZt[lower.tri(ZZt)])) < 1e-8
        }, logical(1))

        if(any(confounded)){
            warning("Random effect with independent observations: ", paste(names(random.levels)[confounded], collapse=", "),
                    " - using dispersion.method='laplace'")
            dispersion.method <- "laplace"
        }
    }

    if(dispersion.method == "fixed"){
        final.list <- runPLGlmm(dispersion)
    } else if(dispersion.method == "reml"){
        # start from u = 0 and an even split of the residual variance, unless initial values are given
        n.sigma <- length(u_indices)
        init.sigma <- rep(var(as.vector(log.y.off - (X %*% curr_beta)))/(n.sigma + 1), n.sigma)
        init.u <- rep(0, ncol(full.Z))
        if(!is.null(glmm.control[["init.sigma"]])) init.sigma <- curr_sigma
        if(!is.null(glmm.control[["init.u"]])) init.u <- curr_u
        final.list <- runPLGlmm(dispersion, start=list(beta=curr_beta, u=init.u, sigma=init.sigma), est.disp=TRUE)
    } else{
        # profile the NB size on the Laplace approximation to the marginal likelihood, with the
        # random effects in the model; each evaluation is a full fit at that size, warm-started
        # from the previous converged fit
        warm <- NULL
        profile.obj <- function(log.disp){
            fit <- runPLGlmm(exp(log.disp), start=warm)
            if(!isTRUE(fit$converged) || any(is.na(fit$FE))){
                return(-.Machine$double.xmax)
            }
            warm <<- list(beta=fit$FE, u=fit$RE, sigma=fit$Sigma)
            laplaceNBLogLik(y=y, X=X, Z=full.Z, offsets=offsets, beta=fit$FE, u=fit$RE,
                            sigma=fit$Sigma, u_indices=u_indices, disp=exp(log.disp))
        }
        disp.opt <- optimize(profile.obj, interval=log(dispersion.interval), maximum=TRUE, tol=1e-2)
        final.list <- runPLGlmm(exp(disp.opt$maximum), start=warm)
        if(disp.opt$objective <= -.Machine$double.xmax){
            warning("No converged fit during the dispersion search - consider dispersion.method='fixed'")
        }
    }

    if(!all(is.na(unlist(final.list[c(1:3)])))){
        # compute Z scores, DF and P-values
        mint <- length(curr_beta)
        cint <- length(curr_u)

        dfs <- Satterthwaite_df(final.list[["COEFF"]], mint, cint, final.list[["SE"]], final.list[["Sigma"]], final.list[["FE"]],
                                final.list[["Vpartial"]], final.list[["VCOV"]], final.list[["Ginv"]], random.levels)
        pvals <- computePvalue(final.list[["t"]], dfs)

        if(any(is.infinite(pvals))){
            stop("Setting infinite p-values to NA")
            pvals[is.infinite(pvals)] <- NA
        }

        final.list[["DF"]] <- dfs
        final.list[["PVALS"]] <- pvals
    }


    # final checks
    inf.params <- is.infinite(c(final.list[["Sigma"]], final.list[["FE"]], final.list[["RE"]]))
    if(sum(inf.params) > 0){
        stop("Infinite parameter estimates - reconsider model or increase sample size")
    }

    return(final.list)
}


#' Laplace approximation to the NB-GLMM marginal log-likelihood
#'
#' @param y numeric vector of counts
#' @param X fixed effect design matrix
#' @param Z full random effect design matrix (one column per random effect level)
#' @param offsets numeric vector of log offsets
#' @param beta,u fixed effect estimates and random effect modes
#' @param sigma variance component per random effect variable
#' @param u_indices list of column indices of \code{Z} for each random effect variable
#' @param disp NB size (Var = mu + mu^2/disp)
#'
#' @details Evaluates log f(y | u) - u^T G^-1 u/2 - log|I + W^1/2 Z G Z^T W^1/2|/2 at the random effect modes,
#' with W = diag(mu/(1 + mu/disp)), the GLM working weights for the log link.
#'
#' @return numeric scalar
#' @keywords internal
#' @importFrom stats dnbinom
laplaceNBLogLik <- function(y, X, Z, offsets, beta, u, sigma, u_indices, disp){
    n <- nrow(Z)
    q <- ncol(Z)
    g <- numeric(q)
    for(k in seq_along(u_indices)){
        g[u_indices[[k]]] <- sigma[k]
    }
    g <- pmax(g, 1e-8)
    mu <- as.vector(exp(offsets + (X %*% beta) + (Z %*% u)))
    ll <- sum(dnbinom(y, size=disp, mu=mu, log=TRUE))
    w <- mu/(1 + mu/disp)
    A <- Z * rep(sqrt(g), each=n) # Z G^1/2
    if(q < n){
        M <- diag(q) + crossprod(A, A * w)
    } else{
        sw <- sqrt(w)
        M <- diag(n) + (sw * tcrossprod(A)) * rep(sw, each=n)
    }
    ldet <- as.numeric(determinant(M, logarithm=TRUE)$modulus)
    ll - 0.5 * sum(u^2/g) - 0.5 * ldet
}


#' Matrix square root of a kinship matrix
#'
#' @param Kin A symmetric n x n \code{matrix}, e.g. a kinship or genetic relationship matrix (GRM)
#' @param tol A numeric scalar, the largest negative eigenvalue that is tolerated, as a proportion of the mean diagonal
#' of \code{Kin}
#'
#' @details The GLMM needs L such that LL^T = K. For a positive-definite K this is the Cholesky factor, and K is returned
#' as is. A GRM is not guaranteed to be positive-definite: e.g. GCTA uses different estimators for the diagonal and
#' off-diagonal elements, so (near-)duplicate samples can give a small negative eigenvalue. Negative eigenvalues down to
#' \code{-tol * mean(diag(Kin))} are set to 0, which gives the closest positive semi-definite matrix to K, and L is its
#' symmetric square root. A more negative eigenvalue means that K is not a covariance matrix, and is an error.
#'
#' The tolerance is relative to the mean diagonal, and not to the largest eigenvalue, because the latter increases with
#' population structure. In simulated GCTA GRMs with 89 samples including a duplicated pair, the smallest eigenvalue was
#' as low as -0.05 times the mean diagonal with 500 SNPs.
#'
#' @return \code{list} containing K, adjusted if necessary, and L.
#' @author Mike Morgan
#' @examples
#' NULL
#'
#' @importFrom Matrix chol t diag
#' @keywords internal
kinshipRoot <- function(Kin, tol=0.1){
    if(anyNA(Kin)){
        stop("NA values in the input covariance matrix")
    }

    L <- tryCatch(suppressWarnings(t(chol(Kin))), error=function(err) NULL)
    if(!is.null(L)){
        return(list("K"=Kin, "L"=L))
    }

    K <- as.matrix(Kin)
    if(!isSymmetric(unname(K))){
        stop("Input covariance matrix is not symmetric")
    }

    K.eigen <- eigen(K, symmetric=TRUE)
    min.eigen <- min(K.eigen$values)
    scale.K <- mean(diag(K))

    if(scale.K <= 0 || min.eigen < -tol * scale.K){
        stop("Input covariance matrix is not positive semi-definite: smallest eigenvalue ", signif(min.eigen, 3),
             ", mean diagonal ", signif(scale.K, 3), ". Negative eigenvalues are only tolerated down to -", tol,
             " x the mean diagonal - check how the matrix was computed")
    }

    # eigenvalues at the level of rounding error, e.g. K has already been adjusted or is of reduced rank, are not reported
    if(min.eigen < -1e-8 * scale.K){
        message("Input covariance matrix has ", sum(K.eigen$values < -1e-8 * scale.K), " small negative eigenvalue(s), smallest ",
                signif(min.eigen, 3), " - setting to 0")
    }

    vals <- pmax(K.eigen$values, 0)
    U <- K.eigen$vectors
    K.psd <- U %*% (vals * t(U))
    L <- U %*% (sqrt(vals) * t(U))
    dimnames(K.psd) <- dimnames(K)
    rownames(L) <- rownames(K)

    return(list("K"=(K.psd + t(K.psd))/2, "L"=L))
}


#' Construct the initial G matrix
#'
#' This function maps the variance estimates onto the full \code{c x q} levels for each random effect. This
#' ensures that the matrices commute in the NB-GLMM solver. This function is included for reference, and
#' should not be used directly
#' @param cluster_levels A \code{list} containing the random effect levels for each variable
#' @param sigmas A \code{matrix} of c X 1, i.e. a column vector, containing the variance component estimates
#' @param Kin A \code{matrix} containing a user-supplied covariance matrix
#'
#' @details Broadcast the variance component estimates to the full \code{c\*q x c\*q} matrix.
#'
#' @return \code{matrix} of the full broadcast variance component estimates.
#' @author Mike Morgan & Alice Kluzer
#'
#' @examples
#' data(sim_nbglmm)
#' random.levels <- list("RE1"=paste("RE1", levels(as.factor(sim_nbglmm$RE1)), sep="_"),
#'                       "RE2"=paste("RE2", levels(as.factor(sim_nbglmm$RE2)), sep="_"))
#' rand.sigma <- matrix(runif(2), ncol=1)
#' rownames(rand.sigma) <- names(random.levels)
#' big.G <- initialiseG(random.levels, rand.sigma)
#' dim(big.G)
#'
#' @importFrom Matrix sparseMatrix diag
#' @export
initialiseG <- function(cluster_levels, sigmas, Kin=NULL){
    # construct the correct size of G given the random effects and variance components
    # names of cluster_levels and columns of Z must match
    # the independent sigmas go on the diagonal and the off-diagonal are the crossed/interactions
    # sigmas must be named
    sum.levels <- sum(unlist(lapply(cluster_levels, length)))
    G <- sparseMatrix(i=sum.levels, j=sum.levels, repr="C", x=0L)
    dimnames(G) <- list(unlist(cluster_levels), unlist(cluster_levels))
    i <- j <- 1

    for(x in seq_len(nrow(sigmas))){
        x.q <- length(cluster_levels[[rownames(sigmas)[x]]])
        if(!is.null(Kin)){
            diag(G[c(i:(i+x.q-1)), c(i:(i+x.q-1)), drop=FALSE]) <- sigmas[x, ] # is this sufficient to transform the sigma to the model scale?
        } else{
            if(rownames(sigmas[x, , drop=FALSE]) %in% c("Genetic")){
                diag(G[c(i:(i+x.q-1)), c(i:(i+x.q-1)), drop=FALSE]) <- sigmas[x, ] #* Kin
            }else{
                diag(G[c(i:(i+x.q-1)), c(i:(i+x.q-1)), drop=FALSE]) <- sigmas[x, ] # is this sufficient to transform the sigma to the model scale?
            }
        }

        i <- j <- i+x.q
    }
    return(as.matrix(G))
}


#' Construct the full Z matrix
#'
#' Using a simplified version of the \code{n x c} Z matrix, with one column per variable, construct the fully broadcast
#' \code{n x (c*q)} binary matrix that maps each individual onto the random effect variable levels. It is not intended
#' for this function to be called by the user directly, but it can be useful to debug mappings between random effect
#' levels and input variables.
#' @param Z A \code{n x c} matrix containing the numeric or character levels
#' @param cluster_levels A \code{list} that maps the column names of Z onto the individual levels
#' @param stand.cols A logical scalar that determines if Z* should be computed which is the row-centered and
#' scaled version of the full Z matrix
#'
#' @details
#' To make sure that matrices commute it is necessary to construct the full \code{n x c*q} matrix. This is a binary
#' matrix where each level of each random effect occupies a column, and the samples/observations are mapped onto
#' the correct levels based on the input Z.
#'
#' @return \code{matrix} Fully broadcast Z matrix with one column per random effect level for all random effect variables
#' in the model.
#' @author Mike Morgan & Alice Kluzer
#'
#' @examples
#' data(sim_nbglmm)
#' random.levels <- list("RE1"=paste("RE1", levels(as.factor(sim_nbglmm$RE1)), sep="_"),
#'                       "RE2"=paste("RE2", levels(as.factor(sim_nbglmm$RE2)), sep="_"))
#' Z <- as.matrix(data.frame("RE1"=paste("RE1", as.numeric(sim_nbglmm$RE1), sep="_"),
#'                           "RE2"=paste("RE2", as.numeric(sim_nbglmm$RE2), sep="_")))
#' fullZ <- initializeFullZ(Z, random.levels)
#' dim(Z)
#' dim(fullZ)
#'
#' @importMethodsFrom Matrix %*%
#' @importFrom Matrix Matrix diag
#' @export
initializeFullZ <- function(Z, cluster_levels, stand.cols=FALSE){

    # construct the full Z with all random effect levels
    n.cols <- ncol(Z)
    z.names <- colnames(Z)
    if(is.null(z.names)){
        stop("Columns of Z must have valid names")
    }

    # check that all of the levels are present in random.levels AND the
    # entries of Z
    all.present <- unlist(sapply(seq_along(cluster_levels), FUN=function(PX){
        if(is.numeric(unique(Z[, PX])) & ncol(Z) != nrow(Z)){
            all(cluster_levels[[PX]] %in% paste0(names(cluster_levels)[PX], unique(Z[, PX])))
        } else if(ncol(Z) == nrow(Z)){
            all(cluster_levels[[PX]] %in% colnames(Z))
        } else {
            all(cluster_levels[[PX]] %in% unique(Z[, PX]))
            }
    }, simplify=FALSE))


    if(!all(all.present)){
        stop("Columns of Z are discordant with input random effect levels")
    }

    col.classes <- apply(Z, 2, class)
    i.z.list <- list()
    for(i in seq_len(n.cols)){
        i.class <- col.classes[i]
        if(i.class %in% c("factor")){ # treat as factors
            i.levels <- levels(Z[, i, drop=FALSE])
            i.levels <- as.factor(paste(sort(as.integer(i.levels))))
            i.z <- sapply(i.levels, FUN=function(X) (Z[, i] == X) + 0, simplify=TRUE)
        } else if(i.class %in% c("character")){
            i.levels <- as.factor(unique(Z[, i, drop=FALSE])) # ordering is arbitrary
            i.z <- sapply(i.levels, FUN=function(X) (Z[, i] == X) + 0, simplify=TRUE)
        } else if(i.class %in% c("numeric")){ # split into unique levels if integer levels
            i.mod <- all(Z[, i, drop=FALSE] %% 1 == 0)
            if(isTRUE(i.mod)){
                i.levels <- unique(Z[, i])
                i.levels <- as.factor(paste(sort(as.integer(i.levels))))
                i.z <- sapply(i.levels, FUN=function(X) (Z[, i] == X) + 0, simplify=TRUE)
            } else{
                i.z <- Z[, i, drop=FALSE] # if float then treat as continuous
            }
        } else if(i.class %in% c("integer")){
            i.levels <- unique(Z[, i])
            i.levels <- as.factor(paste(sort(as.integer(i.levels))))
            i.z <- sapply(i.levels, FUN=function(X) (Z[, i] == X) + 0, simplify=TRUE)
        }

        colnames(i.z) <- cluster_levels[[colnames(Z)[i]]]

        # to standardise or not?
        if(isTRUE(stand.cols)){
            q <- ncol(i.z)
            i.ident <- diag(1L, nrow=nrow(i.z), ncol=nrow(i.z))
            i.star <- i.z - ((i.ident %*% i.z)/q)
            i.z <- i.star
        }

        i.z.list[[colnames(Z)[i]]] <- i.z
    }
    # # Add the residual variance
    # resid.eye <- diag(nrow(Z))
    # colnames(resid.eye) <- rownames(Z)
    # i.z.list[["Residual"]] <- resid.eye
    full.Z <- do.call(cbind, i.z.list)

    return(full.Z)
}


#' Compute the trace of a matrix
#'
#' Exactly what it says on the tin - compute the sum of the matrix diagonal
#' @param x A \code{matrix}
#'
#' @details It computes the matrix trace of a square matrix.
#'
#' @return \code{numeric} scalar of the matrix trace.
#' @author Mike Morgan
#'
#' @examples
#' matrix.trace(matrix(runif(9), ncol=3, nrow=3))
#'
#' @importFrom Matrix diag
#' @export
matrix.trace <- function(x){
    # check is square matrix first
    x.dims <- dim(x)
    if(x.dims[1] != x.dims[2]){
        stop("matrix is not square")
    } else{
        return(sum(diag(x)))
    }
}

#' glmm control default values
#'
#' This will give the default values for the GLMM solver
#' @param ... see \code{fitGLMM} for details
#
#' @details The default values for the parameter estimation convergence is 1e-6, and the
#' maximum number of iterations is 100. In practise if the solver converges it generally does
#' so fairly quickly on moderately well conditioned problems. The default solver is Fisher
#' scoring, but this will switch (with a warning produced) to the NNLS Haseman-Elston solver
#' if negative variance estimates are found.
#'
#' @return \code{list} containing the default values GLMM solver. This can be saved in the
#' user environment and then passed to \link{testNhoods} directly to modify the convergence
#' criteria of the solver that is used.
#' \describe{
#' \item{\code{theta.tol:}}{\code{numeric} scalar that sets the convergence threshold for the
#' parameter inference - this is applied globally to fixed and random effect parameters, and
#' to the variance estimates.}
#' \item{\code{max.iter:}}{\code{numeric} scalar that sets the maximum number of iterations that
#' the NB-GLMM will run for.}
#' \item{\code{solver:}}{\code{character} scalar that sets the solver to use. Valid values are
#' \emph{Fisher}, \emph{HE} or \emph{HE-NNLS}. See \link{fitGLMM} for details.}
#' }
#' @author Mike Morgan
#' @examples
#' mmcontrol <- glmmControl.defaults()
#' mmcontrol
#' mmcontrol$solver <- "HE-NNLS"
#' mmcontrol
#'
#' @export
glmmControl.defaults <- function(...){
    # return the default glmm control values
    return(list(theta.tol=1e-6, max.iter=100, solver='Fisher'))
}


#' Compute the p-value for the fixed effect parameters
#'
#' Based on the asymptotic t-distribution, comptue the 2-tailed p-value that estimate != 0. This
#' function is not intended to be used directly, but is included for reference or if an alternative
#' estimate of the degrees of freedom is available.
#' @param Zscore A numeric vector containing the Z scores for each fixed effect parameter
#' @param df A numeric vector containing the estimated degrees of freedom for each fixed effect
#' parameter
#'
#' @details Based on sampling from a 2-tailed t-distribution with \code{df} degrees of freedom,
#' compute the probability that the calculated \code{Zscore} is greater than or equal to what would be
#' expected from random chance.
#' @return Numeric vector of p-values, 1 per fixed effect parameter
#' @author Mike Morgan & Alice Kluzer
#' @examples
#' NULL
#'
#' @importFrom stats pt
#' @export
computePvalue <- function(Zscore, df) {
    pval <- 2*(pt(abs(Zscore), df, lower.tail=FALSE))
    return(pval)
}


#' @importMethodsFrom Matrix %*% t
#' @importFrom Matrix solve diag
#' @importFrom pracma pinv
###---- first calculate g = derivative of C with respect to sigma ----
function_jac <- function(x, coeff.mat, mint, cint, G_inv, random.levels) {
    UpperLeft <- coeff.mat[c(1:mint), c(1:mint)]
    UpperRight <- coeff.mat[c(1:mint), c((mint+1):(mint+cint))]
    LowerLeft <- coeff.mat[c((mint+1):(mint+cint)), c(1:mint)]
    LowerRight <- coeff.mat[c((mint+1):(mint+cint)), c((mint+1):(mint+cint))] - G_inv

    n <- length(random.levels)
    diag(LowerRight) <- diag(LowerRight) + rep(1/x, times=lengths(random.levels)) #when extending to random slopes, this needs to be changed to a matrix and added to LowerRight directly

    # check for singularity
    lr.tosolve <- LowerRight
    lr.rcond <- rcond(lr.tosolve)

    if(lr.rcond <= 1e-9){
        warning("Coefficient submatrix is nearly singular - using pseudoinverse")
        lr.inv <- pinv(LowerRight)
    } else{
        lr.inv <- solve(LowerRight)
    }

    tosolve.mat <- UpperLeft - UpperRight %*% lr.inv %*% LowerLeft
    rcond.val <- rcond(tosolve.mat)
    if(rcond.val <= 1e-9){
        warning("Coefficient matrix is nearly singular - using pseudoinverse")
        C <- pinv(tosolve.mat)
    } else{
        C <- solve(tosolve.mat)
    }

    return(C)
}


#' Compute degrees of freedom using Satterthwaite method
#'
#' This function is not intended to be called by the user, and is included for reference
#' @param coeff.mat A \code{matrix} class object containing the coefficient matrix from the mixed model equations
#' @param mint A numeric scalar of the number of fixed effect variables in the model
#' @param cint A numeric scalar of the number of random effect variables in the model
#' @param SE A \code{1 x mint} \code{matrix}, i.e. column vector, containing the standard errors of the fixed effect
#' parameter estimates
#' @param curr_sigma A \code{1 x cint matrix}, i.e. column vector, of the variance component parameter estimates
#' @param curr_beta A \code{1 x mint matrix}, i.e. column vector, of the fixed effect parameter estimates
#' @param V_partial A \code{list} of the partial derivatives for each fixed and random effect variable in the model
#' @param V_a A \code{c+m x c+m} variance-covariance matrix of the fixed and random effect variable parameter estimates
#' @param G_inv A \code{nxc X nxc} inverse matrix containing the variance component estimates
#' @param random.levels A \code{list} containing the mapping between the random effect variables and each respective set
#' of levels for said variable.
#'
#' @details The Satterthwaite degrees of freedom are computed, which estimates the numbers of degrees of freedom in the
#' NB-GLMM based on ratio of the squared standard errors and the product of the Jacobians of the variance-covariance matrix
#' from the fixed effect variable parameter estimation with full variance-covariance matrix. For more details see
#' Satterthwaite FE, Biometrics Bulletin (1946) Vol 2 No 6, pp110-114.
#'
#' @return \code{matrix} containing the inferred number of degrees of freedom for the specific model.
#' @author Mike Morgan & Alice Kluzer
#' @examples
#' NULL
#'
#' @importMethodsFrom Matrix %*% t
#' @importFrom Matrix solve diag
#' @importFrom numDeriv jacobian
#' @importFrom pracma pinv
#' @export
Satterthwaite_df <- function(coeff.mat, mint, cint, SE, curr_sigma, curr_beta, V_partial, V_a, G_inv, random.levels) {

    if(any(class(curr_sigma) %in% c("Matrix", "matrix", "dgeMatrix", "dgCMatrix"))){
        curr_sigma <- as.vector(curr_sigma)
    } else{
        stop("Class of curr_sigma not recognised")
    }

    jac <- jacobian(func=function_jac, x=curr_sigma, coeff.mat=coeff.mat, mint=mint, cint=cint, G_inv=G_inv, random.levels=random.levels)
    jac_list <- lapply(1:ncol(jac), function(i)
        array(jac[, i], dim=rep(length(curr_beta), 2))) #when extending to random slopes, this would have to be reformatted into list, where each element belongs to one random effect

    # V_a is provided externally
    df <- rep(NA, length(curr_beta))
    for (i in 1:length(curr_beta)) {
        jac_var_beta <- matrix(unlist(lapply(lapply(jac_list, diag), `[[`, i)), ncol=1) # could this be done with AD?
        denom <- t(jac_var_beta) %*% (V_a) %*% jac_var_beta #g' Va g
        df[i] <- (2*(SE[i]^2))/denom
    }
    return(as.matrix(df))
}
