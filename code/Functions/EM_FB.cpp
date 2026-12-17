// [[Rcpp::depends(RcppArmadillo)]]
// Use the project's existing BLAS linkage and Rcpp, with no per-worker builds.
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
using Vec = std::vector<double>;

// This is a switch of representation, never a floor on any probability.
// Staying above sqrt(DBL_MIN) also keeps products of two scaled messages normal.
const double guard = std::sqrt(std::numeric_limits<double>::min());

double normalise_log(Vec& z) {
    const double peak = *std::max_element(z.begin(), z.end());
    if (!std::isfinite(peak)) return peak;
    long double sum = 0;
    for (double a : z) sum += std::exp(a - peak);
    const double offset = std::log(static_cast<double>(sum));
    for (double& a : z) a = (a - peak) - offset;
    return peak + offset;
}

// Stable log dot product for a row or column whose scaled prediction is tiny.
// Unreachable states (-Inf) remain unreachable, even for reducible chains.
double log_dot(const double* a, int stride, const Vec& b) {
    double peak = R_NegInf;
    for (size_t i = 0; i < b.size(); ++i)
        peak = std::max(peak, a[i * stride] + b[i]);
    if (peak == R_NegInf) return peak;
    long double sum = 0;
    for (size_t i = 0; i < b.size(); ++i)
        sum += std::exp(a[i * stride] + b[i] - peak);
    return peak + std::log(static_cast<double>(sum));
}

void multiply(const double* mat, const Vec& x, Vec& y) {
    const int k = x.size(), one = 1;
    const double alpha = 1, beta = 0;
    F77_CALL(dgemv)("N", &k, &k, &alpha, mat, &k, x.data(), &one, &beta,
                    y.data(), &one FCONE);
}

Rcpp::List impossible(bool expectations) {
    if (expectations)
        Rcpp::stop("The sequence has zero probability under the current parameters.");
    return Rcpp::List::create(Rcpp::_["ll"] = R_NegInf);
}
} // namespace

// E and log_E are the same column-centred emissions. Read only columns in id.
// As in the R path, mLHf adds the per-observation centring offsets exactly once.
// [[Rcpp::export]]
Rcpp::List em_fb_hybrid_cpp(const Rcpp::NumericMatrix& A, const Rcpp::NumericVector& x,
                            const Rcpp::NumericMatrix& E, const Rcpp::IntegerVector& id,
                            bool expectations, const Rcpp::NumericMatrix& log_E, int block) {
    const int k = A.nrow(), n = id.size();
    if (!k || !n || A.ncol() != k || x.size() != k || E.nrow() != k ||
        log_E.nrow() != k || log_E.ncol() != E.ncol() || block < 1)
        Rcpp::stop("Inconsistent sequence or state dimensions.");
    const size_t kk = static_cast<size_t>(k) * k;
    const Rcpp::NumericMatrix At = Rcpp::transpose(A);
    Vec logA(kk), f(k), lf(k), pred(k);
    for (size_t j = 0; j < kk; ++j) logA[j] = std::log(A[j]);

    // Each forward column stores either probabilities or their logs. Keep the
    // latter until smoothing: a tiny but reachable state may dominate later.
    Rcpp::NumericMatrix forward(k, expectations ? n : 0);
    std::vector<unsigned char> logged(expectations ? n : 0);
    bool prev_log = false;
    double ll = 0;
    for (int t = 0; t < n; ++t) {
        if ((t & 4095) == 0) Rcpp::checkUserInterrupt();
        if (id[t] < 1 || id[t] > E.ncol()) Rcpp::stop("Invalid emission index.");
        const size_t col = static_cast<size_t>(id[t] - 1) * k;
        if (t == 0) std::copy(x.begin(), x.end(), pred.begin());
        else multiply(At.begin(), f, pred);

        bool use_log = false;
        long double sum = 0;
        for (int i = 0; i < k; ++i) {
            const double w = pred[i] * E[col+i];
            if (w < guard && std::isfinite(log_E[col+i])) use_log = true;
            sum += w;
        }
        const double total = static_cast<double>(sum);
        use_log = use_log || !(total >= guard) || !std::isfinite(total);
        if (!use_log) {
            for (int i = 0; i < k; ++i) f[i] = (pred[i] * E[col+i]) / total;
            ll += std::log(total);
        } else {
            // Use BLAS predictions where safe. Recompute only ill-scaled
            // components from the previous *log* message when necessary.
            if (t && !prev_log)
                for (int i = 0; i < k; ++i) lf[i] = std::log(f[i]);
            for (int j = 0; j < k; ++j) {
                const double lp = t && pred[j] < guard
                    ? log_dot(logA.data() + static_cast<size_t>(j)*k, 1, lf)
                    : std::log(pred[j]);
                pred[j] = lp + log_E[col+j];
            }
            lf.swap(pred);
            const double scale = normalise_log(lf);
            if (scale == R_NegInf) return impossible(expectations);
            if (!std::isfinite(scale)) Rcpp::stop("Non-finite forward scale.");
            ll += scale;
            for (int i = 0; i < k; ++i) f[i] = std::exp(lf[i]);
        }
        if (expectations) {
            logged[t] = use_log;
            const Vec& store = use_log ? lf : f;
            std::copy(store.begin(), store.end(), forward.begin() + static_cast<size_t>(t)*k);
        }
        prev_log = use_log;
    }
    if (!expectations) return Rcpp::List::create(Rcpp::_["ll"] = ll);

    Rcpp::NumericMatrix gamma(k, n), V(k, k);
    std::copy(f.begin(), f.end(), gamma.begin() + static_cast<size_t>(n-1)*k);
    Vec b(k, 1), lb(k, 0), v(k), lv(k), back(k), xi(kk), piece(kk);
    block = std::min(block, n);
    Vec right(static_cast<size_t>(k) * block);
    bool b_log = false;
    const double one = 1, zero = 0;

    for (int end = n-1; end > 0; ) {
        Rcpp::checkUserInterrupt();
        const int start = std::max(0, end - block);
        int count = 0;
        for (int t = end-1; t >= start; --t) {
            double* left = forward.begin() + static_cast<size_t>(t)*k;
            double* g = gamma.begin() + static_cast<size_t>(t)*k;
            const size_t col = static_cast<size_t>(id[t+1]-1)*k;
            bool log_v = false;
            double peak = 0;
            for (int j = 0; j < k; ++j) {
                v[j] = b[j] * E[col+j];
                if (v[j] < guard && std::isfinite(log_E[col+j])) log_v = true;
                peak = std::max(peak, v[j]);
            }
            if (log_v || !(peak >= guard)) {
                log_v = true;
                for (int j = 0; j < k; ++j)
                    lv[j] = (b_log ? lb[j] : std::log(b[j])) + log_E[col+j];
                peak = *std::max_element(lv.begin(), lv.end());
                if (peak == R_NegInf) return impossible(true);
                for (int j = 0; j < k; ++j) {
                    lv[j] -= peak;
                    v[j] = std::exp(lv[j]);
                }
            } else {
                for (double& a : v) a /= peak;
            }

            multiply(A.begin(), v, back);
            const double largest = *std::max_element(back.begin(), back.end());
            const bool tiny_back = *std::min_element(back.begin(), back.end()) < guard;
            if (logged[t]) {
                for (int i = 0; i < k; ++i) {
                    lf[i] = left[i];
                    left[i] = std::exp(lf[i]);
                }
            }
            long double total = 0;
            for (int i = 0; i < k; ++i) total += (g[i] = left[i] * back[i]);
            const double scale = static_cast<double>(total);

            if (!tiny_back && scale >= guard) {
                // xi(i,j) = A(i,j) * f(i) * v(j) / scale. Divide the tiny
                // factor first, in logs if needed, before it could round to 0.
                // Most edges can still use the block BLAS product.
                const double log_scale = logged[t] || log_v ? std::log(scale) : 0.0;
                for (int i = 0; i < k; ++i) {
                    if (logged[t] && left[i] < guard) {
                        const double w = std::exp(lf[i] - log_scale);
                        g[i] = w * back[i];
                        for (int j = 0; j < k; ++j) {
                            const size_t z = static_cast<size_t>(j)*k+i;
                            V[z] += A[z] * (w * v[j]);
                        }
                        left[i] = 0; // Already counted here, exclude from GEMM.
                    } else {
                        g[i] /= scale;
                    }
                }
                // Compact ordinary columns to the right, in their original
                // order. Moving a column only overwrites one already consumed.
                ++count;
                double* dst = forward.begin() + static_cast<size_t>(end-count)*k;
                if (dst != left) std::copy(left, left+k, dst);
                double* r = right.data() + static_cast<size_t>(block-count)*k;
                for (int j = 0; j < k; ++j)
                    r[j] = log_v && v[j] < guard ? std::exp(lv[j] - log_scale) : v[j] / scale;
            } else {
                // Ill-conditioned edge: normalise all pairs together in logs.
                if (!log_v)
                    for (int j = 0; j < k; ++j) lv[j] = std::log(v[j]);
                if (!logged[t])
                    for (int i = 0; i < k; ++i) lf[i] = std::log(left[i]);
                for (int j = 0; j < k; ++j) {
                    const size_t offset = static_cast<size_t>(j)*k;
                    for (int i = 0; i < k; ++i)
                        xi[offset+i] = logA[offset+i] + lv[j] + lf[i];
                }
                if (normalise_log(xi) == R_NegInf) return impossible(true);
                std::fill(g, g+k, 0);
                for (int j = 0; j < k; ++j) {
                    const size_t offset = static_cast<size_t>(j)*k;
                    for (int i = 0; i < k; ++i) {
                        const double p = std::exp(xi[offset+i]);
                        V[offset+i] += p;
                        g[i] += p;
                    }
                }
            }
            b_log = tiny_back;
            if (tiny_back) {
                // A zero here may reflect a rounded message, not a forbidden path.
                for (int i = 0; i < k; ++i)
                    lb[i] = back[i] < guard ? log_dot(logA.data()+i, k, lv) : std::log(back[i]);
                const double mx = *std::max_element(lb.begin(), lb.end());
                if (mx == R_NegInf) return impossible(true);
                for (int i = 0; i < k; ++i) {
                    lb[i] -= mx;
                    b[i] = std::exp(lb[i]);
                }
            } else {
                for (int i = 0; i < k; ++i) b[i] = back[i] / largest;
            }
        }
        if (count) {
            const double* L = forward.begin() + static_cast<size_t>(end-count)*k;
            const double* R = right.data() + static_cast<size_t>(block-count)*k;
            F77_CALL(dgemm)("N", "T", &k, &k, &count, &one, L, &k, R, &k, &zero,
                            piece.data(), &k FCONE FCONE);
            for (size_t z = 0; z < kk; ++z) V[z] += A[z] * piece[z];
        }
        end = start;
    }
    return Rcpp::List::create(Rcpp::_["ll"] = ll, Rcpp::_["U"] = gamma, Rcpp::_["V"] = V);
}
