#include "computeMatrices.h"
#include<RcppArmadillo.h>
#include<Rcpp.h>
#include "utils.h"
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(openmp)]]
using namespace Rcpp;

arma::vec computeYStar(arma::mat X, arma::vec curr_beta, arma::mat Z, arma::mat Dinv, arma::vec curr_u, arma::vec y,
                       arma::vec offsets){
    // compute the working (pseudo) variable on the model scale.
    // The offsets enter the linear predictor, and therefore mu, but they are known
    // and not estimated, so they must be excluded from y*: the mixed model equations
    // fit X*beta + Z*u to y*, and mu is then recomputed as exp(offsets + X*beta + Z*u).
    // Including the offsets in y* as well counted them twice.
    int n = X.n_rows;
    arma::vec ystar(n);
    arma::vec eta_noff = (X * curr_beta) + (Z * curr_u);
    ystar = eta_noff + Dinv * (y - exp(offsets + eta_noff));
    return ystar;
}


arma::mat computeVmu(arma::vec mu, double r, std::string vardist){
    int n = mu.size();
    arma::mat Vmu(n, n);

    if(vardist == "NB"){
        Vmu = computeVmuNB(mu, r);
    } else if(vardist == "P"){
        Vmu = computeVmuPoisson(mu);
    }

    return Vmu;
}


arma::mat computeVmuNB(arma::vec mu, double r){
    int n = mu.size();
    arma::mat Vmu(n, n);

    Vmu.diag() = (pow(mu, 2)/r) + mu;

    return Vmu;
}

arma::mat computeVmuPoisson(arma::vec mu){
    int n = mu.size();
    arma::mat Vmu(n, n);

    Vmu.diag() = mu;

    return Vmu;
}

arma::mat computeW(double disp, arma::mat Dinv, std::string vardist){
    int n = Dinv.n_cols;
    arma::mat W(n, n);

    if(vardist == "NB"){
        W = computeWNB(disp, Dinv);
    } else if(vardist == "P"){
        W = computeWPoisson(Dinv);
    }

    return W;
}


arma::mat computeWNB(double disp, arma::mat Dinv){
    int n = Dinv.n_cols;
    arma::mat W(n, n);

    // this should be trivial as it is a diagonal matrix
    // D^-1 * V_mu * D^-1 simplifies to a diagonal matrix
    // of disp + 1/mu_i which is (phi * I) + Dinv <- we don't need any multiplication!!
    arma::fmat idisp = arma::eye<arma::fmat>(n, n);
    idisp = (1/disp) * idisp;
    W = idisp + Dinv;
    return W;
}


arma::mat computeWPoisson(arma::mat Dinv){
    int n = Dinv.n_cols;
    arma::mat W(n, n);

    // this should be trivial as it is a diagonal matrix
    // in the Poisson case this simplifies to 1/mu
    W = Dinv;
    return W;
}


arma::mat computeVStar(arma::mat Z, arma::mat G, arma::mat W){
    int n = Z.n_rows;
    arma::mat vstar(n, n);
    // Z.brief_print("Z\n");
    vstar = (Z * G * Z.t()) + W;

    return vstar;
}


arma::mat computePREML (const arma::mat& Vsinv, const arma::mat& X){
    int n = Vsinv.n_cols;

    arma::mat P(n, n);
    arma::mat XtVsinv = X.t() * Vsinv;
    arma::mat sinternal = XtVsinv * X;
    arma::mat _sintP = arma::inv(sinternal);

    P = Vsinv - (Vsinv * X * _sintP * XtVsinv); // dense matrix version is faster than sparse here ¯\_(ツ)_/¯

    return P;
}


arma::mat computeBupdate(const arma::mat& Gdiff, const arma::mat& Z, const arma::mat& Wdiff){
    // compute the update matrix B used for the rank-one updates of the pseudo-covariance
    // B = Z * G_diff * Z^T + W_diff
    // G_diff = G_i-1 - G_i
    // W_diff = W_i-1 - W_i

    return ((Z * Gdiff) * Z.t()) + Wdiff;
    }


arma::mat initialiseG (List u_indices, arma::vec sigmas){
    // construct the correct size of G given the random effects and variance components
    // the independent sigmas go on the diagonal and the off-diagonal are the crossed/interactions
    // this doesn't actually handle the off-diagonal interactions yet
    int c = u_indices.size();
    int stot = 0;

    // sum total number of levels
    for(int i=0; i < c; i++){
        StringVector _ir = u_indices(i);
        stot += _ir.size();
    }

    arma::mat G(stot, stot);
    G = G.zeros();

    // this only fills the diagonal elements of G
    unsigned long i = 0;
    unsigned long j = 0;

    for(unsigned long k=0; k < stot; k++){
        i = k;
        j = k;
        for(int x = 0; x < c; x++){
            arma::uvec _r = u_indices(x);
            unsigned long q = _r.size();
            double _s = sigmas(x);

            for(int l=0; l < q; l++){
                unsigned long _lu = _r(l);

                if(k == _lu - 1){
                    G(i, j) = _s;
                }
            }
        }
    }

    return G;
}


arma::mat subMatG (double sigma, arma::mat broadcast){
    // construct the submatrix for the input variance component
    int nrow = broadcast.n_rows;
    int ncol = broadcast.n_cols;

    arma::mat subG(nrow, ncol);
    subG = sigma * broadcast;

    return subG;
}



arma::mat initialiseG_G (List u_indices, arma::vec sigmas, arma::mat Kin){
    // construct the correct size of G given the random effects and variance components
    // the independent sigmas go on the diagonal and the off-diagonal are the crossed/interactions
    // this doesn't actually handle the off-diagonal interactions yet
    // for the arbitrary covariance case multiply by Kin
    // is the "genetic" sigma always last?
    int c = u_indices.size();
    Rcpp::List Glist(1); // to store the first G

    for(int x = 0; x < c; x++){
        // create the broadcast matrix
        arma::uvec _r = u_indices(x); // the vector of indices of Z that map to the RE
        unsigned long q = _r.size(); // the number of levels for the RE
        double _s = sigmas(x); // the sigma of the RE

        arma::mat sG(q, q);

        if(x == c - 1){
            unsigned long n = Kin.n_cols;
            if(q != n){
                stop("RE indices and dimensions of covariance do not match");
            } else{
                sG = subMatG(_s, Kin);
                // sG.brief_print("sG\n");
            }
        } else{
            // create the rxr identity matrix
            arma::mat rEye(q, q, arma::fill::eye);
            sG = subMatG(_s, rEye);
        }

        // grow G at each iteration here
        if(x == 0){
            Glist(0) = sG;
        } else{
            unsigned long sg_cols = sG.n_cols;
            unsigned long sg_rows = sG.n_rows;

            arma::mat G = Glist(0);

            unsigned long g_cols = G.n_cols;
            unsigned long g_rows = G.n_rows;

            arma::mat gright(g_rows, sg_cols);
            arma::mat gleft(sg_rows, g_cols);

            arma::mat top(g_rows, g_cols + sg_cols);
            arma::mat bottom(sg_rows, sg_cols + g_cols);

            top = arma::join_rows(G, gright);
            bottom = arma::join_rows(gleft, sG);

            arma::mat _G(sg_rows + g_rows, sg_cols + g_cols);
            _G = arma::join_cols(top, bottom);
            Glist(0) = _G;
        }
    }

    arma::mat G = Glist(0);
    return G;
}


arma::mat invGmat_G (List u_indices, arma::vec sigmas, arma::mat Kin){
    // first construct the correct sized G, i.e. c x c, then broadcast this to all RE levels
    // make little G inverse
    int c = u_indices.size();
    int stot = 0;

    // sum total number of levels
    for(int i=0; i < c; i++){
        StringVector _ir = u_indices(i);
        stot += _ir.size();
    }

    // arma::uvec _Gindex(c); // G is always square
    Rcpp::List Glist(1); // to store the first G

    for(int x = 0; x < c; x++){
        // create the broadcast matrix
        arma::uvec _r = u_indices(x); // the vector of indices of Z that map to the RE
        unsigned long q = _r.size(); // the number of levels for the RE
        double _s = sigmas(x); // the sigma of the RE
        double _sinv = 1/_s;

        arma::mat sG(q, q);

        if(x == c - 1){
            unsigned long n = Kin.n_cols;
            if(q != n){
                stop("RE indices and dimensions of covariance do not match");
            } else{
                sG = subMatG(_sinv, Kin); // this needs to be Kin^-1
            }
        } else{
            // create the rxr identity matrix
            arma::mat rEye(q, q, arma::fill::eye);
            sG = subMatG(_sinv, rEye);
        }

        // grow G at each iteration here
        if(x == 0){
            Glist(0) = sG;
        } else{
            unsigned long sg_cols = sG.n_cols;
            unsigned long sg_rows = sG.n_rows;

            arma::mat G = Glist(0);

            unsigned long g_cols = G.n_cols;
            unsigned long g_rows = G.n_rows;

            arma::mat gright(g_rows, sg_cols);
            arma::mat gleft(sg_rows, g_cols);

            arma::mat top(g_rows, g_cols + sg_cols);
            arma::mat bottom(sg_rows, sg_cols + g_cols);

            top = arma::join_rows(G, gright);
            bottom = arma::join_rows(gleft, sG);

            arma::mat _G(sg_rows + g_rows, sg_cols + g_cols);
            _G = arma::join_cols(top, bottom);
            Glist(0) = _G;
        }
    }

    arma::mat G = Glist(0);
    return G;
}



arma::mat invGmat (List u_indices, arma::vec sigmas){
    // first construct the correct sized G, i.e. c x c, then brodcast this to all RE levels
    // make little G inverse
    int c = u_indices.size();
    int stot = 0;
    arma::vec lsigma(c);

    for(int k = 0; k < c; k++){
        lsigma(k) = 1/sigmas(k); // doesn't handle 0's
    }

    // sum total number of levels
    for(int i=0; i < c; i++){
        StringVector _ir = u_indices(i);
        stot += _ir.size();
    }

    arma::mat G(stot, stot);
    G = G.zeros();

    // this only fills the diagonal elements of G
    unsigned long i = 0;
    unsigned long j = 0;

    for(unsigned long k=0; k < stot; k++){
        i = k;
        j = k;
        for(int x = 0; x < c; x++){
            arma::uvec _r = u_indices(x);
            unsigned long q = _r.size();
            double _s = lsigma(x);

            for(int l=0; l < q; l++){
                unsigned long _lu = _r(l);

                if(k == _lu - 1){
                    G(i, j) = _s;
                }
            }
        }
    }

    return G;
}


// arma::mat makePCGFill(const List& u_indices, const arma::mat& Kinv){
//     // this makes a matrix of the same dimension as Ginv but without
//     // the variance components
//
//     // first construct the correct sized G, i.e. c x c, then brodcast this to all RE levels
//     // make little G inverse
//     int c = u_indices.size();
//     int stot = 0;
//
//     // sum total number of levels
//     for(int i=0; i < c; i++){
//         StringVector _ir = u_indices(i);
//         stot += _ir.size();
//     }
//
//     // arma::uvec _Gindex(c); // G is always square
//     Rcpp::List Glist(1); // to store the first G
//
//     for(int x = 0; x < c; x++){
//         // create the broadcast matrix
//         arma::uvec _r = u_indices(x); // the vector of indices of Z that map to the RE
//         unsigned long q = _r.size(); // the number of levels for the RE
//
//         arma::mat sG(q, q);
//
//         if(x == c - 1){
//             unsigned long n = Kinv.n_cols;
//             if(q != n){
//                 stop("RE indices and dimensions of covariance do not match");
//             } else{
//                 sG = Kinv; // sub in 1.0 for 1/sigma
//             }
//         } else{
//             // create the rxr identity matrix
//             arma::mat sG(q, q, arma::fill::eye);
//         }
//
//         // grow G at each iteration here
//         if(x == 0){
//             unsigned long ig_cols = sG.n_cols;
//             unsigned long ig_rows = sG.n_rows;
//             Glist(0) = sG;
//         } else{
//             unsigned long sg_cols = sG.n_cols;
//             unsigned long sg_rows = sG.n_rows;
//
//             arma::mat G = Glist(0);
//
//             unsigned long g_cols = G.n_cols;
//             unsigned long g_rows = G.n_rows;
//
//             arma::mat gright(g_rows, sg_cols);
//             arma::mat gleft(sg_rows, g_cols);
//
//             arma::mat top(g_rows, g_cols + sg_cols);
//             arma::mat bottom(sg_rows, sg_cols + g_cols);
//
//             top = arma::join_rows(G, gright);
//             bottom = arma::join_rows(gleft, sG);
//
//             arma::mat _G(sg_rows + g_rows, sg_cols + g_cols);
//             _G = arma::join_cols(top, bottom);
//             Glist(0) = _G;
//         }
//     }
//
//     arma::mat G = Glist(0);
//     return G;
// }


arma::mat broadcastInverseMatrix(arma::mat matrix, const unsigned int& n){
    // take the individual nxn matrices where n=N/2
    arma::mat A(n, n);
    unsigned int m = 2*n;
    A = matrix.submat(0, 0, n-1, n-1);

    // check for singular sub-matrix
    double _rcond = arma::rcond(A);
    bool is_singular;
    is_singular = _rcond < 1e-9;

    if(is_singular){
        Rcpp::stop("Kinship sub-matrix is singular");
    }

    arma::mat Ainv(n, n);
    Ainv = arma::inv(A);

    arma::mat top(n, m, arma::fill::zeros);
    top = arma::join_rows(Ainv, Ainv);
    arma::mat bot(n, m, arma::fill::zeros);
    bot = arma::join_rows(Ainv, Ainv);

    arma::mat kinverse(m, m, arma::fill::zeros);
    kinverse = arma::join_cols(top, bot);

    return kinverse;
}

