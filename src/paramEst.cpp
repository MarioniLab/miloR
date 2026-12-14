#define ARMA_WARN_LEVEL 1
#include "paramEst.h"
#include "computeMatrices.h"
#include "utils.h"
#include<RcppArmadillo.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include<cmath>
#include<vector>
#include<algorithm>

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]
// using namespace Rcpp;

// All functions used in parameter estimation

arma::vec sigmaScoreREML_arma (const Rcpp::List& pvstar_i, const arma::vec& ystar,
                               const arma::mat& P, const arma::vec& curr_beta,
                               const arma::mat& X, const arma::mat& Vstarinv,
                               const Rcpp::List& remldiffV){
    // Armadillo implementation
    // sparsifying doesn't speed up - overhead is too high
    const int& c = pvstar_i.size();
    const int& n = X.n_rows;
    arma::vec reml_score(c);
    arma::vec ystarminx(n);
    ystarminx = ystar - (X * curr_beta);

    for(int i=0; i < c; i++){
        const arma::mat& P_pvi = pvstar_i(i); // this is Vstar_inv * partial derivative
        const arma::mat& Pdifi = remldiffV(i);

        double lhs = -0.5 * arma::trace(Pdifi);
        arma::mat mid1(1, 1);
        mid1 = arma::trans(ystarminx) * P_pvi * Vstarinv * ystarminx;
        double rhs = 0.5 * mid1[(0, 0)];

        reml_score[i] = lhs + rhs;
    }

    return reml_score;
}


arma::mat sigmaInfoREML_arma (const Rcpp::List& pvstari, const arma::mat& P){
    // REML Fisher/expected information matrix
    // sparsifying this is baaaad for performance
    const int& c = pvstari.size();
    arma::mat sinfo(c, c);

    // this is a symmetric matrix so only need to fill the upper or
    // lower triangle to make it O(n^2/2) rather than O(n^2)
    for(int i=0; i < c; i++){
        const arma::mat& _ipP = pvstari[i]; // this is P * \d Var/ \dsigma

        for(int j=i; j < c; j++){
            const arma::mat& P_jp = pvstari[j]; // this is P * \d Var/ \dsigma

            // Compute trace directly
            double trace = 0.0;
            for(arma::uword k = 0; k < _ipP.n_rows; ++k) {
                trace += arma::dot(_ipP.row(k), P_jp.col(k));
            }

            sinfo(i, j) = 0.5 * trace;
            if(i != j){
                sinfo(j, i) = 0.5 * trace;
            }

        }
    }

    return sinfo;
}


arma::vec sigmaScore (arma::vec ystar, arma::vec beta, arma::mat X, Rcpp::List V_partial, arma::mat V_star_inv){

    int c = V_partial.size();
    int n = X.n_rows;
    arma::vec score(c);
    arma::vec ystarminx(n);
    ystarminx = ystar - (X * beta);

    for(int i=0; i < c; i++){
        arma::mat _ip = V_partial[i];
        double lhs = -0.5 * arma::trace(V_star_inv * _ip);
        arma::mat rhs_mat(1, 1);

        rhs_mat = ystarminx.t() * V_star_inv * _ip * V_star_inv * ystarminx;
        score[i] = lhs + 0.5 * rhs_mat(0, 0);
    }

    return score;
}


arma::mat sigmaInformation (arma::mat V_star_inv, Rcpp::List V_partial){
    int c = V_partial.size();
    int n = V_star_inv.n_cols;
    arma::mat sinfo = arma::zeros(c, c);

    for(int i=0; i < c; i++){
        arma::mat _ip = V_partial(i);
        for(int j=0; j < c; j++){
            arma::mat _jp = V_partial(j);

            arma::mat _inmat(n, n);
            double _tr = 0.0;
            _inmat = V_star_inv * _ip * V_star_inv * _jp;
            _tr = 0.5 * arma::trace(_inmat);

            sinfo(i, j) = _tr;
        }
    }

    return sinfo;
}


arma::vec fisherScore (const arma::mat& hess, const arma::vec& score_vec, const arma::vec& theta_hat){
    // sequentially update the parameter using the Newton-Raphson algorithm
    // theta ~= theta_hat + hess^-1 * score
    // this needs to be in a direction of descent towards a minimum
    int m = theta_hat.size();
    arma::vec theta(m, arma::fill::zeros);
    arma::mat hessinv(hess.n_rows, hess.n_cols);

    // will need a check here for singular hessians...
    double _rcond = arma::rcond(hess);
    if(_rcond < 1e-9){
        Rcpp::warning("Variance Component Hessian is computationally singular");
        hessinv = arma::pinv(hess);
    } else{
        hessinv = arma::inv(hess); // always use pinv? solve() and inv() are most sensitive than R versions
    }
    theta = theta_hat + (hessinv * score_vec);

    return theta;
}


arma::mat coeffMatrix(const arma::mat& X, const arma::mat& XtWinv, const arma::mat& ZtWinv,
                      const arma::mat& Z, const arma::mat& Ginv){
    // compute the components of the coefficient matrix for the MMEs
    // sparsification _does_ help here, despite the added overhead
    // unsparsify
    int c = Z.n_cols;
    int m = X.n_cols;
    arma::mat lhs(m+c, m+c);

    lhs(arma::span(0, m-1), arma::span(0, m-1)) = XtWinv * X;
    lhs(arma::span(0, m-1), arma::span(m, m+c-1)) = XtWinv * Z;
    lhs(arma::span(m, m+c-1), arma::span(0, m-1)) = ZtWinv * X;
    lhs(arma::span(m, m+c-1), arma::span(m, m+c-1)) = ZtWinv * Z + Ginv;

    return lhs;
}


arma::vec solveEquations (const int& c, const int& m, const arma::mat& ZtWinv, const arma::mat& XtWinv,
                          const arma::mat& coeffmat, const arma::vec& beta, const arma::vec& u, const arma::vec& ystar){
    // solve the mixed model equations
    arma::vec rhs_beta(m);
    arma::vec rhs_u(c);
    arma::mat rhs(m+c, 1);

    arma::vec theta_up(m+c, arma::fill::zeros);
    arma::mat I = arma::eye(arma::size(coeffmat));
    arma::mat lm_eye = arma::eye(arma::size(coeffmat));
    arma::mat _coeff = coeffmat;
    double lambda = 1e-1;
    double lambda_step = 10;
    double _illcond_eps = 1e-6;
    double _lcond_target = 1e-5;

    rhs_beta.col(0) = XtWinv * ystar;
    rhs_u.col(0) = ZtWinv * ystar;

    rhs = arma::join_cols(rhs_beta, rhs_u);

    // need a check for singular hessian here
    double _rcond = arma::rcond(coeffmat);

    try{
        if(_rcond < 1e-9){
            Rcpp::warning("Coefficients Hessian is computationally singular - trying pseudoinverse");
            // poorly conditioned system - switch to regularisation to find a solution?
            // add a small diagonal element to coeffmat
            theta_up = arma::solve(_coeff, rhs, arma::solve_opts::no_approx);
        } else{
            // can we just use solve here instead?
            // if the coefficient matrix is singular then do we resort to pinv?
            theta_up = arma::solve(coeffmat, rhs, arma::solve_opts::fast);
        }
    } catch(std::exception const& ex){
        forward_exception_to_r(ex);
    } catch(...){
        Rf_error("c++ exception (unknown reason)");
    }
    return theta_up;
}


arma::mat computeZstar(const arma::mat& Z, const arma::vec& curr_sigma, const Rcpp::List& u_indices){
    // use the A = LL^T, ZL = Z* trick similar to lme4 - described in more detail
    // in https://onlinelibrary.wiley.com/doi/epdf/10.1046/j.1439-0388.2002.00327.x
    // this assumes that G is PSD - it will fail if it is not

    // compute the Cholesky of G
    int stot = Z.n_cols;
    int n = Z.n_rows;
    arma::mat G(stot, stot);
    G = initialiseG(u_indices, curr_sigma);

    arma::mat cholG(stot, stot);
    try{
        cholG = arma::chol(G, "lower");
    } catch(std::exception &ex){
        Rcpp::stop("G is not positive (semi) definite - Cholesky failed");
        // forward_exception_to_r(ex);
    } catch(...){
        Rf_error("c++ exception (unknown reason)");
    }

    // construct Z*=ZL
    arma::mat Zstar(n, stot);
    Zstar = Z * cholG;

    return Zstar;
}


arma::vec estHasemanElstonGenetic(const arma::mat& Z, const arma::mat& PREML, const arma::mat& PZ,
                                  const Rcpp::List& u_indices, const arma::vec& ystar, const arma::mat& Kin, const arma::mat& W){
    // use HasemanElston regression to estimate variance components
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix, no diag
    unsigned int i, j;      // Declare loop variables i and j for OpenMP
    double _ycovij; // Declare temp_value

    // direct computation of Ycovar with OpenMP?
    arma::mat lycovar = PREML * ystar; // n * n
    arma::mat rycovar = ystar.t() * PREML.t(); // n * n
    arma::mat Ycovar = lycovar * rycovar;

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar));
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ = vectoriseZGenetic(Z, u_indices, PREML, PZ, Kin, W); // projection already applied

    // solve by linear least squares
    arma::vec he_update(c+1);

    // use OSL here for starters
    he_update = arma::solve(vecZ, Ybig, arma::solve_opts::fast);

    return he_update.tail(c);
}


arma::vec estHasemanElston(const arma::mat& Z, const arma::mat& PREML,
                           const Rcpp::List& u_indices, const arma::vec& ystar,
                           const arma::mat& PZ, const arma::mat& W){
    // use HasemanElston regression to estimate variance components
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix
    unsigned int i, j;      // Declare loop variables i and j for OpenMP
    double _ycovij; // Declare temp_value


    // direct computation of Ycovar with OpenMP?
    arma::mat lycovar = PREML * ystar; // n * n
    arma::mat rycovar = ystar.t() * PREML.t(); // n * n
    arma::mat Ycovar = lycovar * rycovar;

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar));
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ = vectoriseZ(Z, u_indices, PREML, PZ, W); // projection already applied

    // solve by linear least squares
    arma::vec he_update(c+1);

    he_update = arma::solve(vecZ, Ybig, arma::solve_opts::fast);

    return he_update.tail(c);
}


arma::vec estHasemanElstonML(const arma::mat& Z, const Rcpp::List& u_indices, const arma::vec& ystar, const arma::mat& W){
    // use HasemanElston regression to estimate variance components
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix

    // sparsify just the multiplication steps.
    arma::mat Ycovar(ystar * ystar.t());

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar));
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ(nsq, c+1);
    vecZ = vectoriseZML(Z, u_indices, W); // projection already applied

    // solve by linear least squares
    arma::vec he_update(c+1);

    // use OSL here for starters
    he_update = arma::solve(vecZ, Ybig, arma::solve_opts::fast);

    return he_update.tail(c);
}


arma::vec estHasemanElstonConstrained(const arma::mat& Z, const arma::mat& PREML, const Rcpp::List& u_indices,
                                      const arma::vec& ystar, arma::vec he_update, const int& Iters,
                                      const arma::mat& PZ, const arma::mat& W){
    // use constrained HasemanElston regression to estimate variance components - using a NNLS estimator
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    // however, there is no reason this "residual" paramer has to be constrained...
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix

    // is this more expensive than the for-loop approach?
    arma::mat lycovar = PREML * ystar; // n * n
    arma::mat rycovar = ystar.t() * PREML.t(); // n * n
    arma::mat Ycovar = lycovar * rycovar;

    // select the lower triangular elements, including the diagonal?
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar)); // -1 excludes diagonal
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ = vectoriseZ(Z, u_indices, PREML, PZ, W); // projection already applied

    // solve by linear least squares
    arma::vec _he_update(c+1);

    // Tried RcppML NNLS but arma <> eigen cast is too expensive
    _he_update = nnlsSolve(vecZ, Ybig, _he_update, Iters);

    return _he_update;
}


arma::vec estHasemanElstonConstrainedML(const arma::mat& Z, const Rcpp::List& u_indices,
                                        const arma::vec& ystar, arma::vec he_update, const int& Iters, const arma::mat& W){
    // use constrained HasemanElston regression to estimate variance components - using a NNLS estimator
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    // however, there is no reason this "residual" paramer has to be constrained...
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix

    // sparsify just the multiplication steps.
    arma::mat Ycovar(ystar * ystar.t());

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar));
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ(nsq, c+1);
    vecZ = vectoriseZML(Z, u_indices, W); // projection already applied

    // solve by linear least squares
    arma::vec _he_update(c+1);
    _he_update = nnlsSolve(vecZ, Ybig, _he_update, Iters);

    return _he_update;
}


arma::vec estHasemanElstonConstrainedGenetic(const arma::mat& Z, const arma::mat& PREML,
                                             const arma::mat& PZ,
                                             const Rcpp::List& u_indices,
                                             const arma::vec& ystar, const arma::mat& Kin,
                                             arma::vec he_update, const int& Iters, const arma::mat& W){
    // use constrained HasemanElston regression to estimate variance components - using a NNLS estimator
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix
    unsigned int i, j;      // Declare loop variables i and j for OpenMP

    // is this more expensive than the for-loop approach?
    arma::mat lycovar = PREML * ystar; // n * n
    arma::mat rycovar = ystar.t() * PREML.t(); // n * n
    arma::mat Ycovar = lycovar * rycovar;

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar));
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ = vectoriseZGenetic(Z, u_indices, PREML, PZ, Kin, W); // projection already applied

    arma::vec _he_update(c+1);
    _he_update = nnlsSolve(vecZ, Ybig, _he_update, Iters);

    return _he_update;
}


arma::vec estHasemanElstonConstrainedGeneticML(const arma::mat& Z,
                                               const Rcpp::List& u_indices,
                                               const arma::vec& ystar, const arma::mat& Kin,
                                               arma::vec he_update, const int& Iters, const arma::mat& W){
    // use constrained HasemanElston regression to estimate variance components - using a NNLS estimator
    // vectorize everything
    // we will also estimate a "residual" variance parameter
    unsigned int n = ystar.size();
    unsigned int c = u_indices.size(); // number of variance components
    unsigned long nsq = (n * (n + 1)/2); //size of vectorised components using just upper or lower triangle of covariance matrix
    unsigned int i, j;      // Declare loop variables i and j for OpenMP

    // is this more expensive than the for-loop approach?
    arma::mat Ycovar = ystar * ystar.t();

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = trimatl_ind(arma::size(Ycovar));
    arma::vec Ybig = Ycovar(lower_indices);

    // sequentially vectorise ZZ^T - this automatically adds a vectorised identity matrix
    // for the "residual" variance
    arma::mat vecZ = vectoriseZGeneticML(Z, u_indices, Kin, W); // projection already applied

    arma::vec _he_update(c+1);
    _he_update = nnlsSolve(vecZ, Ybig, _he_update, Iters);

    return _he_update;}



arma::vec nnlsSolve(const arma::mat& vecZ, const arma::vec& Y, arma::vec nnls_update, const int& Iters){
    // Lawson and Hanson active set algorithm for min ||Y - vecZ * x|| subject to x >= 0,
    // solved on the normal equations (vecZ has only c+1 columns but O(n^2) rows).
    // The previous implementation put every coefficient in the passive set when started
    // from x = 0, so its stopping rule held before the first iteration and it returned 0
    // for all variance components. nnls_update and Iters are kept for interface stability;
    // the solver always starts from x = 0.
    const unsigned int m = vecZ.n_cols;
    arma::mat ZtZ = vecZ.t() * vecZ;
    arma::vec ZtY = vecZ.t() * Y;
    double wtol = 1e-10 * std::max(1.0, arma::abs(ZtY).max());

    arma::vec x(m, arma::fill::zeros);
    std::vector<bool> passive(m, false);
    arma::vec w = ZtY - ZtZ * x;
    const int maxit = 30 * m + 30;
    int outer = 0;

    while(outer < maxit){
        outer++;
        // most positive gradient among the coefficients held at 0
        int jmax = -1;
        double wmax = wtol;
        for(unsigned int j=0; j < m; j++){
            if(!passive[j] && w[j] > wmax){
                wmax = w[j];
                jmax = j;
            }
        }

        if(jmax < 0){
            break; // KKT conditions hold
        }
        passive[jmax] = true;

        int inner = 0;
        while(inner < maxit){
            inner++;
            std::vector<arma::uword> pidx;
            for(unsigned int j=0; j < m; j++){
                if(passive[j]) pidx.push_back(j);
            }
            if(pidx.empty()){
                break;
            }

            arma::uvec P(pidx);
            arma::vec s(m, arma::fill::zeros);
            arma::vec sP;
            bool ok = arma::solve(sP, ZtZ.submat(P, P), ZtY.elem(P), arma::solve_opts::no_approx);
            if(!ok){
                sP = arma::pinv(ZtZ.submat(P, P)) * ZtY.elem(P);
            }
            s.elem(P) = sP;

            if(all(sP > 0)){
                x = s;
                break;
            }

            // step towards s until the first passive coefficient reaches 0
            double alpha = 1.0;
            for(unsigned int k=0; k < P.n_elem; k++){
                arma::uword j = P[k];
                if(s[j] <= 0){
                    double denom = x[j] - s[j];
                    double aj = denom > 0 ? x[j]/denom : 0.0;
                    alpha = std::min(alpha, aj);
                }
            }
            x = x + alpha * (s - x);

            for(unsigned int k=0; k < P.n_elem; k++){
                arma::uword j = P[k];
                if(x[j] <= 0 || (s[j] <= 0 && std::abs(x[j]) < 1e-14)){
                    x[j] = 0.0;
                    passive[j] = false;
                }
            }
        }

        if(!passive[jmax] && x[jmax] == 0.0){
            break; // numerically degenerate: the entering coefficient cannot move off 0
        }

        w = ZtY - ZtZ * x;
    }

    return x;
}


arma::vec fastNnlsSolve(const arma::mat& vecZ, const arma::vec& Y){
    // This uses the Fast Approximate Solution Trajectory NNLS
    // from https://stackoverflow.com/questions/58006606/rcpp-implementation-of-fast-nonnegative-least-squares

    // assumes the problem is not ill-conditioned - how realistic is this?
    // vecZ is almost _never_ square
    int m = vecZ.n_rows;
    arma::mat A(m, m);
    A = vecZ * vecZ.t();
    arma::vec nnls_update = arma::solve(A, Y,
                                        arma::solve_opts::likely_sympd + arma::solve_opts::fast);

    while(any(nnls_update < 0)){
        // define the feasible set P as all estimates > 0
        arma::uvec nonzero = find(nnls_update > 0);

        // reset estimates
        nnls_update.zeros();

        // now solve the OLS problem for params in the feasible set
        nnls_update(nonzero) = arma::solve(vecZ.submat(nonzero, nonzero), Y.elem(nonzero),
                    arma::solve_opts::likely_sympd + arma::solve_opts::fast);
    }
    return nnls_update;
}


arma::mat vectoriseZ(const arma::mat& Z, const Rcpp::List& u_indices, const arma::mat& P,
                     const arma::mat& PZ, const arma::mat& W){
    // sequentially vectorise the columns ZZ^T that map to each random effect
    // pre- and post- multiply by the REML projection matrix
    // make use of pre-computed PZ
    int c = u_indices.size();
    int n = Z.n_rows;
    unsigned long nsq = (n * (n + 1)/2);

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = arma::trimatl_ind(arma::size(P));

    // do we need an intercept term?

    arma::mat vecMat(nsq, c+1);
    // residual term of the pseudo-likelihood model: E[P y* y*^T P] = sum_k sigma_k P Z_k Z_k^T P + P W P
    arma::mat PWP = P * W * P.t();
    vecMat.col(0) = PWP(lower_indices);

    for(int i=0; i < c; i++){
        // extract the elements of u_indices
        arma::uvec u_idx = u_indices(i);
        arma::mat _pZZT = PZ.cols(u_idx - 1) * Z.cols(u_idx - 1).t() * P.t(); // this will be slow

        arma::vec _vZ = _pZZT(lower_indices);
        // vecMat.col(i) = _vZ;
        vecMat.col(i+1) = _vZ;
    }

    return vecMat;
}


arma::mat vectoriseZML(const arma::mat& Z, const Rcpp::List& u_indices, const arma::mat& W){
    // sequentially vectorise the columns ZZ^T that map to each random effect
    // pre- and post- multiply by the REML projection matrix
    int c = u_indices.size();
    int n = Z.n_rows;
    unsigned long nsq = (n * (n + 1)/2);

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = arma::trimatl_ind(arma::size(n, n));
    arma::mat vecMat(nsq, c+1);
    // arma::mat vecMat(nsq, c);
    // vecMat.col(0) = arma::ones(nsq); // vector of 1s for the intercept?
    // residual term of the pseudo-likelihood model: E[r r^T] = sum_k sigma_k Z_k Z_k^T + W, r = y* - X*beta
    vecMat.col(0) = W(lower_indices);

    for(int i=0; i < c; i++){
        // extract the elements of u_indices
        arma::uvec u_idx = u_indices(i);
        arma::mat _ZZT = (Z.cols(u_idx - 1) * Z.cols(u_idx - 1).t());

        // vectorise
        arma::vec _vecZ = _ZZT(lower_indices);
        vecMat.col(i+1) = _vecZ;
        // vecMat.col(i) = _vecZ;
    }

    return vecMat;
}


arma::mat vectoriseZGenetic(const arma::mat& Z, const Rcpp::List& u_indices,
                            const arma::mat& P, const arma::mat& PZ,
                            const arma::mat& Kin, const arma::mat& W){
    // sequentially vectorise the columns ZZ^T that map to each random effect
    // pre- and post- multiply by the REML projection matrix
    // this needs to use PZ
    int c = u_indices.size();
    int n = Z.n_rows;
    // unsigned long nsq = pow(static_cast<float>(n), 2);
    unsigned long nsq = (n * (n + 1)/2); // remove the n diagonal elements

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = arma::trimatl_ind(arma::size(P));
    arma::mat vecMat(nsq, c+1);
    // arma::mat vecMat(nsq, c);
    // vecMat.col(0) = arma::ones(nsq); // vector of 1s for the intercept?
    // residual term of the pseudo-likelihood model: E[P y* y*^T P] = sum_k sigma_k P Z_k Z_k^T P + P W P
    arma::mat PWP = P * W * P.t();
    vecMat.col(0) = PWP(lower_indices);

    for(int i=0; i < c; i++){
        // extract the elements of u_indices
        arma::uvec u_idx = u_indices(i);

        // always set the last component to the genetic variance if there is a kinship matrix
        if(i == c-1){
            // arma::vec _vecZ = Kin(lower_indices);
            // Cholesky LL^T of kinship == ZZ^T
            arma::mat _ZZT = PZ.cols(u_idx - 1) * Z.cols(u_idx - 1).t() * P.t(); // REML projection

            // vectorise
            arma::vec _vecZ = _ZZT(lower_indices);
            vecMat.col(i+1) = _vecZ;
            // vecMat.col(i) = _vecZ;
        } else{
            // compute Z_i Z_i^T
            arma::mat _ZZT = PZ.cols(u_idx - 1) * Z.cols(u_idx - 1).t() * P.t(); // REML projection

            // vectorise
            arma::vec _vecZ = _ZZT(lower_indices);
            vecMat.col(i+1) = _vecZ;
            // vecMat.col(i) = _vecZ;
        }
    }

    return vecMat;
}

arma::mat vectoriseZGeneticML(const arma::mat& Z, const Rcpp::List& u_indices,
                              const arma::mat& Kin, const arma::mat& W){
    // sequentially vectorise the columns ZZ^T that map to each random effect
    // pre- and post- multiply by the REML projection matrix
    // this needs to use PZ
    int c = u_indices.size();
    int n = Z.n_rows;
    // unsigned long nsq = pow(static_cast<float>(n), 2);
    unsigned long nsq = (n * (n + 1)/2); // remove the n diagonal elements

    // select the upper triangular elements, including the diagonal
    arma::uvec lower_indices = arma::trimatl_ind(arma::size(Kin));
    arma::mat vecMat(nsq, c+1);
    // arma::mat vecMat(nsq, c);
    // vecMat.col(0) = arma::ones(nsq); // vector of 1s for the intercept?
    // residual term of the pseudo-likelihood model: E[r r^T] = sum_k sigma_k Z_k Z_k^T + W, r = y* - X*beta
    vecMat.col(0) = W(lower_indices);

    for(int i=0; i < c; i++){
        // extract the elements of u_indices
        arma::uvec u_idx = u_indices(i);

        // always set the last component to the genetic variance if there is a kinship matrix
        if(i == c-1){
            // arma::vec _vecZ = Kin(lower_indices);
            // Cholesky LL^T of kinship == ZZ^T
            arma::mat _ZZT = Z.cols(u_idx - 1) * Z.cols(u_idx - 1).t();

            // vectorise
            arma::vec _vecZ = _ZZT(lower_indices);
            vecMat.col(i+1) = _vecZ;
            // vecMat.col(i) = _vecZ;
        } else{
            // compute Z_i Z_i^T
            arma::mat _ZZT = Z.cols(u_idx - 1) * Z.cols(u_idx - 1).t();

            // vectorise
            arma::vec _vecZ = _ZZT(lower_indices);
            vecMat.col(i+1) = _vecZ;
            // vecMat.col(i) = _vecZ;
        }
    }

    return vecMat;
}


void checkAliasedRE(const arma::mat& Z, const Rcpp::List& u_indices, const arma::mat& PREML,
                    const arma::mat& Vinv){
    // A random effect whose columns lie in the span of the fixed effects has P * Z_k = 0: the data carry no
    // information on its variance, which would stay at its starting value and inflate the standard errors
    for(int k=0; k < u_indices.size(); k++){
        arma::uvec u_idx = u_indices[k];
        const arma::mat Zk = Z.cols(u_idx - 1);
        double info = arma::accu((PREML * Zk) % Zk);
        double total = arma::accu((Vinv * Zk) % Zk);
        if(info < 1e-8 * total){
            Rcpp::stop("Random effect %i is collinear with the fixed effects - its variance is not identifiable", k+1);
        }
    }
}


arma::vec aiPhiSigma(const arma::mat& Z, const Rcpp::List& u_indices, const arma::mat& PREML,
                     const arma::mat& Tmat, const arma::vec& ystar, const arma::vec& curr_par,
                     const arma::vec& lower, const arma::vec& upper, arma::mat& AI){
    // One bounded average information (AI) scoring step for par = (tau, sigma_1, ..., sigma_c), tau = 1/phi.
    // The pseudo-variable has variance V* = sum_k sigma_k Z_k Z_k^T + tau * I + D^-1 with D^-1 known, so the
    // inverse NB size is a variance component with the identity as its covariance, and can be estimated
    // jointly with the others rather than by a separate search.
    // Tmat is P for REML and V*^-1 for ML; the quadratic forms use the REML projection in both cases.
    const int c = u_indices.size();
    const int p = c + 1;
    const int n = Z.n_rows;

    arma::vec Py = PREML * ystar;
    arma::mat KPy(n, p); // dV*/dpar_k * P * y*
    arma::vec score(p);
    KPy.col(0) = Py;
    score[0] = 0.5 * (arma::dot(Py, Py) - arma::trace(Tmat));

    for(int k=0; k < c; k++){
        arma::uvec u_idx = u_indices[k];
        const arma::mat Zk = Z.cols(u_idx - 1);
        KPy.col(k+1) = Zk * (Zk.t() * Py);
        score[k+1] = 0.5 * (arma::dot(Py, KPy.col(k+1)) - arma::accu((Tmat * Zk) % Zk));
    }

    AI = 0.5 * KPy.t() * (PREML * KPy);
    AI = 0.5 * (AI + AI.t());

    // scaled to unit diagonal, as tau and sigma can differ by orders of magnitude
    arma::vec ai_sd = arma::sqrt(AI.diag());
    if(all(ai_sd > 0)){
        if(arma::rcond(AI / (ai_sd * ai_sd.t())) < 1e-9){
            Rcpp::warning("Variance Component Hessian is computationally singular");
        }
    }

    // maximise the local quadratic subject to the bounds: parameters start held if they are at a bound
    // with the score pointing outwards, and any that would cross a bound are moved to it and held
    arma::vec par = arma::min(arma::max(curr_par, lower), upper);
    std::vector<bool> held(p, false);
    for(int k=0; k < p; k++){
        held[k] = (par[k] <= lower[k] && score[k] <= 0) || (par[k] >= upper[k] && score[k] >= 0);
    }
    arma::vec step(p, arma::fill::zeros);

    for(int pass=0; pass < p; pass++){
        std::vector<arma::uword> fr, hd;
        for(int k=0; k < p; k++){
            if(held[k]) hd.push_back(k); else fr.push_back(k);
        }
        if(fr.empty()) break;

        arma::uvec F(fr);
        arma::vec rhs = score.elem(F);
        if(!hd.empty()){
            arma::uvec H(hd);
            rhs -= AI.submat(F, H) * step.elem(H);
        }

        arma::vec d;
        bool ok = arma::solve(d, AI.submat(F, F), rhs, arma::solve_opts::no_approx);
        if(!ok){
            d = arma::pinv(AI.submat(F, F)) * rhs;
        }

        bool crossed = false;
        for(unsigned int j=0; j < F.n_elem; j++){
            arma::uword k = F[j];
            double cand = par[k] + d[j];
            if(cand < lower[k] || cand > upper[k]){
                step[k] = (cand < lower[k] ? lower[k] : upper[k]) - par[k];
                held[k] = true;
                crossed = true;
            } else{
                step[k] = d[j];
            }
        }
        if(!crossed) break;
    }

    return arma::min(arma::max(par + step, lower), upper);
}


arma::vec estHasemanElstonPhi(const arma::mat& Z, const Rcpp::List& u_indices, const arma::mat& P,
                              const arma::mat& PZ, const arma::vec& ystar, const arma::mat& Dinv,
                              const bool& nonneg){
    // Haseman-Elston regression for (tau, sigma_1, ..., sigma_c), tau = 1/phi, from
    // E[P y* y*^T P] - P D^-1 P = tau * P P + sum_k sigma_k P Z_k Z_k^T P
    // For ML pass P = I and ystar = y* - X*beta
    const int c = u_indices.size();
    arma::uvec lower_indices = arma::trimatl_ind(arma::size(P));

    arma::vec Py = P * ystar;
    arma::mat PDi = P;
    PDi.each_row() %= Dinv.diag().t();
    arma::mat lhs = Py * Py.t() - PDi * P.t();
    arma::vec Ybig = lhs(lower_indices);

    arma::mat vecMat(lower_indices.n_elem, c+1);
    arma::mat PPt = P * P.t();
    vecMat.col(0) = PPt(lower_indices);

    for(int k=0; k < c; k++){
        arma::uvec u_idx = u_indices[k];
        arma::mat PZk = PZ.cols(u_idx - 1);
        arma::mat PKP = PZk * PZk.t();
        vecMat.col(k+1) = PKP(lower_indices);
    }

    arma::vec par(c+1, arma::fill::zeros);
    if(nonneg){
        par = nnlsSolve(vecMat, Ybig, par, 0);
    } else{
        par = arma::solve(vecMat, Ybig, arma::solve_opts::fast);
    }
    return par;
}


double phiLineSearch(double disp, double lower, double upper, const int& c,
                     const arma::vec& mu, const arma::mat& Ginv, double pi,
                     const arma::vec& curr_u, const arma::vec& sigma,
                     const arma::vec& y){
    // perform a bisection search for dispersion
    // evaluate the loglihood at each bound
    arma::mat littleG(c, c, arma::fill::zeros);

    for(int i=0; i<c; i++){
        littleG(i, i) = sigma(i);
    }

    double normlihood = normLogLik(c, Ginv, littleG, curr_u, pi);
    double half_logli = nbLogLik(mu, disp/2.0, y) - normlihood;
    double up_logli = nbLogLik(mu, lower, y) - normlihood;
    double lo_logli = nbLogLik(mu, upper, y) - normlihood;
    double new_disp = 0.0;

    bool comp_vals = false;

    if(lo_logli < up_logli){
        new_disp = lower;
    } else{
        new_disp = upper;
    }

    return new_disp;
}


double phiGoldenSearch(double disp, double lower, double upper, const int& c,
                       const arma::vec& mu, const arma::mat& Ginv, double pi,
                       const arma::vec& curr_u, const arma::vec& sigma,
                       const arma::vec& y){

    // perform a golden section search
    // function inspired by https://drlvk.github.io/nm/section-golden-section.html
    // this only requires a single call to this function

    double tol = 1e-2; // tolerance for phi
    double r = (3 - std::sqrt(5))/2.0;
    double pc = lower + r*(upper - lower);
    double pd = upper - r*(upper - lower);

    // make non-broadcast G matrix
    arma::mat littleG(c, c, arma::fill::zeros);

    for(int i=0; i<c; i++){
        littleG(i, i) = sigma(i);
    }

    // evaluate normal likelihood - should this be the pseudo-likelihood instead?
    double normlihood = normLogLik(c, Ginv, littleG, curr_u, pi);

    // evaluate NB liklihood
    double c_logli = nbLogLik(mu, pc, y) - normlihood;
    double d_logli = nbLogLik(mu, pd, y) - normlihood;

    // iteratively choose either c or d and discard anything to the
    // left or right, respectively.
    while((upper - lower) >= tol){
        if(c_logli > d_logli){
            upper = pd;
            pd = pc;
            d_logli = c_logli;
            pc = lower + r*(upper - lower);
            c_logli =  nbLogLik(mu, pc, y) - normlihood;
        } else{
            lower = pc;
            pc = pd;
            c_logli = d_logli;
            pd = upper - r*(upper - lower);
            d_logli = nbLogLik(mu, pd, y) - normlihood;
        }
    }

    // return the mid-point between [c, d]
    double new_disp = (pc + pd)/2.0;
    return new_disp;
}


double phiMME(const arma::vec& y, const arma::vec& curr_sigma){
    // use the pseudovariance and method of moments
    double ps_bar = arma::var(y);
    double y_bar = arma::mean(y);
    double sigma_sum = arma::sum(y);
    double denom = 1e-2;
    double disp_mme = 1e-2;

    denom = ps_bar - y_bar - sigma_sum;
    // check for near zero denom that could blow
    // up the estimate
    if(denom < 1e-2){
        disp_mme = 1e-2;
    } else{
        disp_mme = 1/denom;
    }

    return disp_mme;
}



double nbLogLik(const arma::vec& mu, double phi, const arma::vec& y){
    double logli = 0.0;
    arma::vec logli_indiv(y.n_rows);
    arma::vec muphi(y.n_rows);
    muphi = mu/(mu + phi);

    // element wise multiplication of y and other equation elements
    // NB log-likelihood with mean mu and size phi (Var = mu + mu^2/phi)
    // log f(y) = lgamma(y + phi) - lgamma(phi) - lgamma(y + 1) + y*log(mu/(mu + phi)) + phi*log(phi/(mu + phi))
    logli_indiv = arma::lgamma(y + phi) - std::lgamma(phi) - arma::lgamma(y + 1) +
        y % arma::log(muphi) + phi * arma::log(phi/(mu + phi));

    logli = arma::sum(logli_indiv);
    return logli;
}


double normLogLik(const int& c, const arma::mat& Ginv, const arma::mat& G,
                  const arma::vec& curr_u, double pi){
    double cdouble = (double)c;
    double detG = arma::det(G);
    double logdet = std::log(detG);

    arma::vec normlog_indiv = ((cdouble/2.0) * std::log(2*pi)) - (0.5 * logdet) - (0.5 * (curr_u.t() * Ginv * curr_u));
    double normlihood = arma::sum(normlog_indiv);

    return normlihood;
}



