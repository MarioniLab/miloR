#include <Rcpp.h>
#include <cmath>
#include <unordered_map>
#include <vector>
using namespace Rcpp;

// Within-neighbourhood Euclidean distances for calcNhoodDistance().
//
// Computes, in one call, the n x n distance matrix of every neighbourhood and
// returns each one as a dgCMatrix with the same contents as
// as(.calc_distance(rd[cells, , drop = FALSE]), "dgCMatrix"): every entry
// stored (including the zero diagonal), the neighbourhood's cell names as
// row and column names. Each distance sums the squared differences over the
// d columns from left to right and takes the square root, as .calc_distance
// does. On x86_64 R's sum() accumulates in long double, so values can differ
// from .calc_distance in the last bits (~1e-14); elsewhere they are identical.
//
// Neighbourhoods of the same size share their i, p and Dim slot vectors.

// Fills x (column-major n x n) with the pairwise distances of the n rows of
// rd (N x d, column-major) listed in row_idx (0-based).
static void pdist_into(const double* rd, int N, int d, const int* row_idx,
                       int n, double* x, std::vector<double>& buf) {
    // gather the rows so that each cell's coordinates are contiguous
    buf.resize((size_t)n * (size_t)d);
    for (int t = 0; t < n; t++) {
        double* row = buf.data() + (size_t)t * d;
        for (int k = 0; k < d; k++) row[k] = rd[(R_xlen_t)k * N + row_idx[t]];
    }
    for (int j = 0; j < n - 1; j++) {
        const double* yj = buf.data() + (size_t)j * d;
        for (int i = j + 1; i < n; i++) {
            const double* yi = buf.data() + (size_t)i * d;
            double s = 0.0;
            for (int k = 0; k < d; k++) {
                double dv = yi[k] - yj[k];
                s += dv * dv;
            }
            double v = std::sqrt(s);
            x[(R_xlen_t)j * n + i] = v;
            x[(R_xlen_t)i * n + j] = v;
        }
    }
}

// [[Rcpp::export(name = ".nhood_distances_cpp")]]
List nhood_distances_cpp(NumericMatrix rd, IntegerMatrix non_zero, int n_nhoods,
                         SEXP cell_names) {
    const int N = rd.nrow();
    const int d = rd.ncol();
    const double* rd_px = REAL(rd);
    const int nz = non_zero.nrow();
    const bool have_names = cell_names != R_NilValue && TYPEOF(cell_names) == STRSXP;

    // group the 1-based (row, nhood) pairs of which(arr.ind = TRUE) by
    // neighbourhood, keeping their order
    std::vector<int> counts(n_nhoods, 0);
    for (int t = 0; t < nz; t++) {
        int col = non_zero(t, 1);
        if (col >= 1 && col <= n_nhoods) counts[col - 1]++;
    }
    std::vector<int> starts(n_nhoods + 1, 0);
    for (int X = 0; X < n_nhoods; X++) starts[X + 1] = starts[X] + counts[X];
    std::vector<int> rows(starts[n_nhoods]);
    std::vector<int> cursor(n_nhoods, 0);
    for (int t = 0; t < nz; t++) {
        int col = non_zero(t, 1);
        if (col < 1 || col > n_nhoods) continue;
        rows[starts[col - 1] + cursor[col - 1]++] = non_zero(t, 0) - 1;
    }

    std::unordered_map<int, IntegerVector> i_cache, p_cache, dim_cache;
    std::vector<double> buf;
    List out(n_nhoods);

    for (int X = 0; X < n_nhoods; X++) {
        const int n = counts[X];
        const int* row_idx = rows.data() + starts[X];

        auto it_i = i_cache.find(n);
        if (it_i == i_cache.end()) {
            IntegerVector iv((R_xlen_t)n * n);
            for (int j = 0; j < n; j++)
                for (int i = 0; i < n; i++) iv[(R_xlen_t)j * n + i] = i;
            IntegerVector pv(n + 1);
            for (int j = 0; j <= n; j++) pv[j] = j * n;
            it_i = i_cache.emplace(n, iv).first;
            p_cache.emplace(n, pv);
            dim_cache.emplace(n, IntegerVector::create(n, n));
        }

        NumericVector xv((R_xlen_t)n * n);  // zero-filled: the diagonal
        if (n > 1) pdist_into(rd_px, N, d, row_idx, n, xv.begin(), buf);

        List dimnames = List::create(R_NilValue, R_NilValue);
        if (have_names && n > 0) {
            CharacterVector rn(n);
            for (int t = 0; t < n; t++) rn[t] = STRING_ELT(cell_names, row_idx[t]);
            dimnames = List::create(rn, rn);
        }

        S4 m("dgCMatrix");
        m.slot("i") = it_i->second;
        m.slot("p") = p_cache[n];
        m.slot("x") = xv;
        m.slot("Dim") = dim_cache[n];
        m.slot("Dimnames") = dimnames;
        out[X] = m;
    }
    return out;
}
