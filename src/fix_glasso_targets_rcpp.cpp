// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// The joint lasso of Spectral Correction for every target, with the events'
// fixed random order (stable draws) and the share of the fits that keep
// each source. For one target, each pass over its negative events:
//   - takes the subsample that comes first in the fixed order;
//   - gathers the sums and cross-products of every fluorophore over the
//     subsample's events of even and of odd index, about the subsample's
//     means. Every fit below is made from these, with no further pass over
//     the events: the path on all events (the two halves added), the path on
//     each half, and each half's error on the path fitted to the other;
//   - follows the lasso path by cyclic coordinate descent on the Gram matrix
//     of the centred, standardised sources, warm-started down the grid and
//     stopped by the duality gap;
//   - takes the sparsest penalty within the margin of the best held-out
//     error, refits its sources by least squares, counts the share of the
//     fits at that penalty and its two neighbours that keep each source, and
//     gives a source kept only by some of them its least-squares coefficient;
//   - re-decides negativity with the row removed.
// A target whose sums cannot be solved (a singular refit, a half with too
// few events, a held-out error that is not a number) is reported for the
// caller to fit.

namespace {

struct LassoJob {
    const double* u_t; const double* tm_t; const double* lifted_t; const double* priority;
    R_xlen_t n_all; int n_fluor;
    int min_negative; int max_events; int max_passes; double mask_tolerance;
    int n_lambda; double lambda_min_ratio; double margin_frac; int refit;
    double tolerance; double max_coefficient; double cd_tol; int cd_max_iter;
    double key_base; double order_turn;
    double* beta_out; double* share_out; double* span_out; int* status_out;
};

// Sums and cross-products of the F fluorophores over a set of events, about fixed centres.
struct Moments {
    double n = 0.0;
    std::vector<double> sum;        // F
    std::vector<double> cross;      // F x F, full
    void reset(int f) { n = 0.0; sum.assign(f, 0.0); cross.assign(static_cast<std::size_t>(f) * f, 0.0); }
};

// Solve a x = b for symmetric positive definite a (m x m, overwritten) by Cholesky; false when it is not.
static bool solve_spd(std::vector<double>& a, std::vector<double>& b, int m) {
    for (int j = 0; j < m; ++j) {
        double d = a[static_cast<std::size_t>(j) * m + j];
        for (int k = 0; k < j; ++k) d -= a[static_cast<std::size_t>(j) * m + k] * a[static_cast<std::size_t>(j) * m + k];
        if (!(d > 1e-12 * std::fabs(a[static_cast<std::size_t>(j) * m + j])) || !std::isfinite(d)) return false;
        d = std::sqrt(d);
        a[static_cast<std::size_t>(j) * m + j] = d;
        for (int i = j + 1; i < m; ++i) {
            double v = a[static_cast<std::size_t>(i) * m + j];
            for (int k = 0; k < j; ++k) v -= a[static_cast<std::size_t>(i) * m + k] * a[static_cast<std::size_t>(j) * m + k];
            a[static_cast<std::size_t>(i) * m + j] = v / d;
        }
    }
    for (int i = 0; i < m; ++i) {
        double v = b[i];
        for (int k = 0; k < i; ++k) v -= a[static_cast<std::size_t>(i) * m + k] * b[k];
        b[i] = v / a[static_cast<std::size_t>(i) * m + i];
    }
    for (int i = m - 1; i >= 0; --i) {
        double v = b[i];
        for (int k = i + 1; k < m; ++k) v -= a[static_cast<std::size_t>(k) * m + i] * b[k];
        b[i] = v / a[static_cast<std::size_t>(i) * m + i];
    }
    return true;
}

// One penalty of the lasso path by cyclic coordinate descent on the Gram matrix (p x p, of standardised
// sources) and xy, warm-started from w with h = gram x w kept in step. alpha is the penalty times the event
// count. Stops once a sweep changes no coefficient by more than tol of the largest and the duality gap is under
// tol times y_norm2 (the objective and stopping rule of scikit-learn's lasso_path).
static void solve_penalty(const double* gram, const double* xy, int p, double alpha, double y_norm2, double tol,
                          int max_iter, double* w, double* h) {
    const double gap_tol = tol * y_norm2;
    for (int sweep = 0; sweep < max_iter; ++sweep) {
        double w_max = 0.0, d_w_max = 0.0;
        for (int a = 0; a < p; ++a) {
            const double* row = &gram[static_cast<std::size_t>(a) * p];
            const double diag = row[a];
            if (diag == 0.0) continue;
            const double before = w[a];
            if (before != 0.0) for (int b = 0; b < p; ++b) h[b] -= before * row[b];
            const double pull = xy[a] - h[a];
            const double size = std::fabs(pull) - alpha;
            const double now = size > 0.0 ? (pull > 0.0 ? size : -size) / diag : 0.0;
            w[a] = now;
            if (now != 0.0) for (int b = 0; b < p; ++b) h[b] += now * row[b];
            d_w_max = std::max(d_w_max, std::fabs(now - before));
            w_max = std::max(w_max, std::fabs(now));
        }
        if (w_max == 0.0 || d_w_max / w_max <= tol || sweep == max_iter - 1) {
            double q_dot_w = 0.0, w_h = 0.0, w_abs = 0.0, dual = 0.0;
            for (int a = 0; a < p; ++a) {
                q_dot_w += w[a] * xy[a];
                w_h += w[a] * h[a];
                w_abs += std::fabs(w[a]);
                dual = std::max(dual, std::fabs(xy[a] - h[a]));
            }
            const double r_norm2 = y_norm2 + w_h - 2.0 * q_dot_w;
            double shrink = 1.0, gap = r_norm2;
            if (dual > alpha) {
                shrink = alpha / dual;
                gap = 0.5 * (r_norm2 + r_norm2 * shrink * shrink);
            }
            gap += alpha * w_abs - shrink * y_norm2 + shrink * q_dot_w;
            if (gap < gap_tol) break;
        }
    }
}

// The lasso path of target t on its sources from a set's moments. beta is p x n_lambda (sources in index
// order, original scale), intercept one per penalty, relative to the centres the moments are about. With
// build_grid the penalties run from the largest that leaves any source down to lambda_min_ratio of it; false
// when that largest penalty is not a positive number (the path is then all zeros).
struct PathScratch {
    std::vector<double> gram, xy, scale, mean, w, h;
};

static bool lasso_path_of(const Moments& mo, int f, int t, const LassoJob& job, bool build_grid,
                          std::vector<double>& grid, std::vector<double>& beta, std::vector<double>& intercept,
                          PathScratch& ws) {
    const int p = f - 1;
    const int n_lambda = job.n_lambda;
    const double n = mo.n;
    auto source = [t](int a) { return a < t ? a : a + 1; };
    auto centred = [&mo, f, n](int j, int k) {
        return mo.cross[static_cast<std::size_t>(j) * f + k] - mo.sum[j] * mo.sum[k] / n;
    };
    ws.gram.assign(static_cast<std::size_t>(p) * p, 0.0);
    ws.xy.assign(p, 0.0);
    ws.scale.assign(p, 1.0);
    ws.mean.assign(p, 0.0);
    for (int a = 0; a < p; ++a) {
        int j = source(a);
        ws.mean[a] = mo.sum[j] / n;
        double sd = std::sqrt(centred(j, j) / n);
        ws.scale[a] = sd > 0.0 ? sd : 1.0;
    }
    for (int a = 0; a < p; ++a) {
        int j = source(a);
        ws.xy[a] = centred(j, t) / ws.scale[a];
        for (int b = a; b < p; ++b) {
            double v = centred(j, source(b)) / (ws.scale[a] * ws.scale[b]);
            ws.gram[static_cast<std::size_t>(a) * p + b] = v;
            ws.gram[static_cast<std::size_t>(b) * p + a] = v;
        }
    }
    const double y_mean = mo.sum[t] / n;
    const double y_norm2 = centred(t, t);
    beta.assign(static_cast<std::size_t>(p) * n_lambda, 0.0);
    intercept.assign(n_lambda, y_mean);
    if (build_grid) {
        double top = 0.0;
        for (int a = 0; a < p; ++a) top = std::max(top, std::fabs(ws.xy[a]));
        double lambda_max = top / n;
        grid.assign(n_lambda, 0.0);
        if (!std::isfinite(lambda_max) || !(lambda_max > 0.0)) return false;
        for (int l = 0; l < n_lambda; ++l) {
            double at = n_lambda > 1 ? static_cast<double>(l) / static_cast<double>(n_lambda - 1) : 0.0;
            grid[l] = lambda_max * std::pow(job.lambda_min_ratio, at);
        }
    }
    ws.w.assign(p, 0.0);
    ws.h.assign(p, 0.0);                                        // gram x w
    for (int l = 0; l < n_lambda; ++l) {
        const double alpha = grid[l] * n;
        // At the largest penalty of a grid built here no source enters: the fit is zero by definition and is
        // not left to the rounding of the cross-products.
        if (!(build_grid && l == 0))
            solve_penalty(ws.gram.data(), ws.xy.data(), p, alpha, y_norm2, job.cd_tol, job.cd_max_iter, ws.w.data(), ws.h.data());
        double shift = 0.0;
        for (int a = 0; a < p; ++a) {
            double b = ws.w[a] / ws.scale[a];
            beta[static_cast<std::size_t>(a) * n_lambda + l] = b;
            shift += ws.mean[a] * b;
        }
        intercept[l] = y_mean - shift;
    }
    return true;
}

// Mean squared error on a set (its moments) of the path fitted elsewhere, one value per penalty.
static void held_out_error(const Moments& mo, int f, int t, int n_lambda, const std::vector<double>& beta,
                           const std::vector<double>& intercept, std::vector<double>& mse,
                           std::vector<int>& kept, std::vector<double>& coef) {
    const int p = f - 1;
    auto source = [t](int a) { return a < t ? a : a + 1; };
    mse.assign(n_lambda, 0.0);
    for (int l = 0; l < n_lambda; ++l) {
        kept.clear();
        coef.clear();
        for (int a = 0; a < p; ++a) {
            double b = beta[static_cast<std::size_t>(a) * n_lambda + l];
            if (b != 0.0) {
                kept.push_back(source(a));
                coef.push_back(b);
            }
        }
        double total = mo.cross[static_cast<std::size_t>(t) * f + t];
        double sums = mo.sum[t];
        for (std::size_t a = 0; a < kept.size(); ++a) {
            total -= 2.0 * coef[a] * mo.cross[static_cast<std::size_t>(kept[a]) * f + t];
            sums -= coef[a] * mo.sum[kept[a]];
            for (std::size_t b = 0; b < kept.size(); ++b)
                total += coef[a] * coef[b] * mo.cross[static_cast<std::size_t>(kept[a]) * f + kept[b]];
        }
        const double c = intercept[l];
        mse[l] = (total - 2.0 * c * sums + mo.n * c * c) / mo.n;
    }
}

// Least squares of target t on the listed sources (with an intercept) from a set's moments; false when singular.
static bool least_squares_of(const Moments& mo, int f, int t, const std::vector<int>& cols,
                             std::vector<double>& a, std::vector<double>& b) {
    const int m = static_cast<int>(cols.size());
    const double n = mo.n;
    a.assign(static_cast<std::size_t>(m) * m, 0.0);
    b.assign(m, 0.0);
    for (int i = 0; i < m; ++i) {
        b[i] = mo.cross[static_cast<std::size_t>(cols[i]) * f + t] - mo.sum[cols[i]] * mo.sum[t] / n;
        for (int j = 0; j < m; ++j)
            a[static_cast<std::size_t>(i) * m + j] = mo.cross[static_cast<std::size_t>(cols[i]) * f + cols[j]]
                                                - mo.sum[cols[i]] * mo.sum[cols[j]] / n;
    }
    return solve_spd(a, b, m);
}

void run_lasso(const LassoJob& job, std::atomic<int>& next) {
    const int f = job.n_fluor;
    const int p = f - 1;
    const R_xlen_t n_all = job.n_all;
    const int n_lambda = job.n_lambda;
    std::vector<unsigned char> neg_mask(n_all), nxt_mask(n_all);
    std::vector<R_xlen_t> neg, idx;
    std::vector<double> order, ranked, centre(f), rows, grid, mse_a, mse_b, coef, a_mat, b_vec, fitted, removed;
    std::vector<double> beta_full, beta_a, beta_b, icpt_full, icpt_a, icpt_b, b(f), kept_in(f), taken(f);
    std::vector<int> kept, cols;
    Moments half[2], whole;
    PathScratch ws;
    for (;;) {
        int t = next.fetch_add(1);
        if (t >= f) break;
        double* beta_row = job.beta_out + static_cast<std::size_t>(t) * f;
        double* share_row = job.share_out + static_cast<std::size_t>(t) * f;
        double* span_row = job.span_out + static_cast<std::size_t>(t) * f;
        for (int k = 0; k < f; ++k) { beta_row[k] = 0.0; share_row[k] = 0.0; span_row[k] = 0.0; }
        job.status_out[t] = 0;
        const double* yt = job.u_t + static_cast<std::size_t>(t) * n_all;
        const double* tmt = job.tm_t + static_cast<std::size_t>(t) * n_all;
        const double* lift = job.lifted_t ? job.lifted_t + static_cast<std::size_t>(t) * n_all : nullptr;
        neg.clear();
        for (R_xlen_t i = 0; i < n_all; ++i) {
            double v = lift ? yt[i] - lift[i] : yt[i];
            neg_mask[i] = v <= tmt[i];
            if (neg_mask[i]) neg.push_back(i);
        }
        if (static_cast<int>(neg.size()) < job.min_negative) { job.status_out[t] = 1; continue; }
        const double turn = (job.key_base + static_cast<double>(t)) * job.order_turn;
        bool failed = false, fitted_once = false;
        std::fill(b.begin(), b.end(), 0.0);
        std::fill(kept_in.begin(), kept_in.end(), 0.0);
        for (int pass = 0; pass < std::max(job.max_passes, 1); ++pass) {
            // the events that come first in the fixed order
            const R_xlen_t members = static_cast<R_xlen_t>(neg.size());
            idx.clear();
            if (members <= job.max_events) {
                idx = neg;
            } else {
                // only the members near the front of the order are ranked (all of them if that leaves too few)
                const double size = static_cast<double>(job.max_events);
                const double front = (size + 6.0 * std::sqrt(size)) / static_cast<double>(members);
                order.resize(members);
                ranked.clear();
                for (R_xlen_t e = 0; e < members; ++e) {
                    double v = job.priority[neg[e]] + turn;
                    order[e] = v - std::floor(v);
                    if (order[e] < front) ranked.push_back(order[e]);
                }
                if (static_cast<int>(ranked.size()) < job.max_events) ranked = order;
                std::nth_element(ranked.begin(), ranked.begin() + (job.max_events - 1), ranked.end());
                const double last = ranked[job.max_events - 1];
                for (R_xlen_t e = 0; e < members && static_cast<int>(idx.size()) < job.max_events; ++e)
                    if (order[e] <= last) idx.push_back(neg[e]);
            }
            const int n_idx = static_cast<int>(idx.size());
            // values about the subsample's means, events x fluorophores
            rows.resize(static_cast<std::size_t>(n_idx) * f);
            std::fill(centre.begin(), centre.end(), 0.0);
            for (int j = 0; j < f; ++j) {
                const double* from = job.u_t + static_cast<std::size_t>(j) * n_all;
                for (int e = 0; e < n_idx; ++e) {
                    const double v = from[idx[e]];
                    rows[static_cast<std::size_t>(e) * f + j] = v;
                    centre[j] += v;
                }
            }
            for (int j = 0; j < f; ++j) centre[j] /= static_cast<double>(n_idx);
            for (int e = 0; e < n_idx; ++e) {
                double* to = &rows[static_cast<std::size_t>(e) * f];
                for (int j = 0; j < f; ++j) to[j] -= centre[j];
            }
            half[0].reset(f);
            half[1].reset(f);
            for (int e = 0; e < n_idx; ++e) {
                Moments& mo = half[idx[e] % 2];
                const double* d = &rows[static_cast<std::size_t>(e) * f];
                mo.n += 1.0;
                for (int j = 0; j < f; ++j) {
                    const double dj = d[j];
                    mo.sum[j] += dj;
                    double* cj = &mo.cross[static_cast<std::size_t>(j) * f];
                    for (int k = j; k < f; ++k) cj[k] += dj * d[k];
                }
            }
            whole.reset(f);
            for (int h = 0; h < 2; ++h) {
                for (int j = 0; j < f; ++j)
                    for (int k = 0; k < j; ++k)
                        half[h].cross[static_cast<std::size_t>(j) * f + k] = half[h].cross[static_cast<std::size_t>(k) * f + j];
                whole.n += half[h].n;
                for (int j = 0; j < f; ++j) whole.sum[j] += half[h].sum[j];
                for (std::size_t q = 0; q < whole.cross.size(); ++q) whole.cross[q] += half[h].cross[q];
            }
            if (half[0].n < 2.0 || half[1].n < 2.0) { failed = true; break; }
            std::fill(b.begin(), b.end(), 0.0);
            std::fill(kept_in.begin(), kept_in.end(), 0.0);
            fitted_once = true;
            if (lasso_path_of(whole, f, t, job, true, grid, beta_full, icpt_full, ws)) {
                lasso_path_of(half[0], f, t, job, false, grid, beta_a, icpt_a, ws);
                lasso_path_of(half[1], f, t, job, false, grid, beta_b, icpt_b, ws);
                held_out_error(half[1], f, t, n_lambda, beta_a, icpt_a, mse_a, kept, coef);
                held_out_error(half[0], f, t, n_lambda, beta_b, icpt_b, mse_b, kept, coef);
                int best = 0;
                bool finite = true;
                for (int l = 0; l < n_lambda; ++l) {
                    mse_a[l] += mse_b[l];
                    if (!std::isfinite(mse_a[l])) finite = false;
                    if (mse_a[l] < mse_a[best]) best = l;
                }
                if (!finite) { failed = true; break; }
                const double reduction = mse_a[0] - mse_a[best];
                int li = 0;
                if (reduction > 0.0) {
                    const double limit = mse_a[best] + job.margin_frac * reduction;
                    while (li < n_lambda && !(mse_a[li] <= limit)) ++li;
                }
                auto source = [t](int a) { return a < t ? a : a + 1; };
                cols.clear();
                for (int a = 0; a < p; ++a) {
                    double v = beta_full[static_cast<std::size_t>(a) * n_lambda + li];
                    b[source(a)] = v;
                    if (v != 0.0) cols.push_back(source(a));
                }
                if (job.refit && !cols.empty()) {
                    if (!least_squares_of(whole, f, t, cols, a_mat, fitted)) { failed = true; break; }
                    for (std::size_t c = 0; c < cols.size(); ++c) b[cols[c]] = fitted[c];
                }
                // the share of the fits at the chosen penalty and its neighbours that keep each source
                int fits = 0;
                for (int l = std::max(li - 1, 0); l <= std::min(li + 1, n_lambda - 1); ++l) {
                    fits += 3;
                    for (int a = 0; a < p; ++a) {
                        std::size_t at = static_cast<std::size_t>(a) * n_lambda + l;
                        kept_in[source(a)] += (beta_full[at] != 0.0) + (beta_a[at] != 0.0) + (beta_b[at] != 0.0);
                    }
                }
                std::vector<int> some;
                bool extra = false;
                for (int a = 0; a < p; ++a) {
                    int j = source(a);
                    kept_in[j] /= static_cast<double>(fits);
                    if (kept_in[j] > 0.0) {
                        some.push_back(j);
                        if (beta_full[static_cast<std::size_t>(a) * n_lambda + li] == 0.0) extra = true;
                    }
                }
                if (extra) {
                    if (!least_squares_of(whole, f, t, some, a_mat, fitted)) { failed = true; break; }
                    for (std::size_t c = 0; c < some.size(); ++c) {
                        int j = some[c];
                        int a = j < t ? j : j - 1;
                        if (beta_full[static_cast<std::size_t>(a) * n_lambda + li] == 0.0) b[j] = fitted[c];
                    }
                }
            }
            for (int k = 0; k < f; ++k) {
                if (std::fabs(b[k]) < job.tolerance || std::fabs(b[k]) > job.max_coefficient) b[k] = 0.0;
                if (b[k] == 0.0) kept_in[k] = 0.0;
                taken[k] = b[k] * kept_in[k];
            }
            // negativity with the fitted row removed
            R_xlen_t count = 0, moved = 0;
            cols.clear();
            for (int k = 0; k < f; ++k) if (taken[k] != 0.0) cols.push_back(k);
            removed.assign(n_all, 0.0);
            for (int k : cols) {
                const double* uk = job.u_t + static_cast<std::size_t>(k) * n_all;
                const double part = taken[k];
                for (R_xlen_t i = 0; i < n_all; ++i) removed[i] += uk[i] * part;
            }
            for (R_xlen_t i = 0; i < n_all; ++i) {
                nxt_mask[i] = yt[i] - removed[i] <= tmt[i];
                count += nxt_mask[i];
                moved += nxt_mask[i] != neg_mask[i];
            }
            if (count < job.min_negative) break;
            const bool settled = static_cast<double>(moved) / static_cast<double>(std::max<R_xlen_t>(members, 1))
                                 <= job.mask_tolerance;
            neg_mask.swap(nxt_mask);
            neg.clear();
            for (R_xlen_t i = 0; i < n_all; ++i) if (neg_mask[i]) neg.push_back(i);
            if (settled) break;
        }
        if (failed || !fitted_once) { job.status_out[t] = 2; continue; }
        cols.clear();
        for (int k = 0; k < f; ++k) {
            beta_row[k] = b[k];
            share_row[k] = kept_in[k];
            if (b[k] != 0.0) cols.push_back(k);
        }
        if (neg.size() > 1) {
            // each kept source's range over the target's negative events
            for (int k : cols) {
                const double* uk = job.u_t + static_cast<std::size_t>(k) * n_all;
                double lo = uk[neg[0]], hi = uk[neg[0]];
                for (R_xlen_t i : neg) {
                    const double v = uk[i];
                    lo = v < lo ? v : lo;
                    hi = v > hi ? v : hi;
                }
                span_row[k] = hi - lo;
            }
        }
    }
}

}  // namespace

//' Lasso Path Solved to a Duality Gap (C++)
//'
//' @description
//' Compiled form of AutoSpectral's `.sc.lasso.cd()`, with the same numbers:
//' the lasso path on the Gram matrix of standardised sources by cyclic
//' coordinate descent, warm-started down the penalties. Each penalty is
//' solved until a sweep changes no coefficient by more than `tol` of the
//' largest and the duality gap is under `tol` times `y_norm2`, which is
//' the objective and stopping rule of scikit-learn's `lasso_path`.
//'
//' @param gram Numeric matrix, the Gram matrix `Z'Z` of the centred,
//'   standardised sources.
//' @param xy Numeric vector, `Z'y` with `y` centred.
//' @param alphas Numeric vector, the penalties times the event count,
//'   largest first.
//' @param y_norm2 double, the centred target's sum of squares.
//' @param tol double, the duality gap each penalty is solved to, as a share
//'   of `y_norm2`.
//' @param max_iter int, most sweeps per penalty.
//'
//' @return Numeric matrix, sources x penalties.
//'
//' @export
// [[Rcpp::export]]
NumericMatrix fix_lasso_gap_path_rcpp( NumericMatrix gram, NumericVector xy, NumericVector alphas, double y_norm2,
                                       double tol = 1e-12, int max_iter = 10000 ) {
  const int p = xy.size();
  if ( gram.nrow() != p || gram.ncol() != p ) stop( "gram must be square, one row per entry of xy." );
  const int n_alpha = alphas.size();
  NumericMatrix out( p, n_alpha );
  std::vector<double> w( p, 0.0 ), h( p, 0.0 );
  for ( int l = 0; l < n_alpha; ++l ) {
    solve_penalty( gram.begin(), xy.begin(), p, alphas[ l ], y_norm2, tol, max_iter, w.data(), h.data() );
    for ( int a = 0; a < p; ++a ) out( a, l ) = w[ a ];
  }
  return out;
}

//' Joint Lasso of Every Target for Spectral Correction (C++)
//'
//' @description
//' Compiled form of AutoSpectral's `.sc.glasso.matrix()` for the events'
//' fixed random order (`stable.draws`) with the share of the fits
//' (`glasso.share`): each target's negative events regressed on every other
//' fluorophore by the lasso, the penalty chosen on two held-out halves, the
//' selection refitted by least squares, and negativity re-decided with the
//' fitted row removed, for up to `max_passes` passes.
//'
//' The events are read in place, and every fit of a target is made from one
//' pass over its subsample: the sums and cross-products of the fluorophores
//' over the events of even and of odd index give the path on all events,
//' the path on each half and each half's error on the other half's path.
//' With the path solved tightly (`cd_tol` of 1e-10 or less) the numbers are
//' R's to about 1e-13: the refits here solve the normal equations. Targets
//' are independent and are split across `n_threads` OpenMP threads, with
//' the same result for any `n_threads`.
//'
//' @param u Numeric matrix, events x fluorophores, the compensated
//'   abundances.
//' @param tm Numeric matrix, events x fluorophores, each event's upper
//'   negativity boundary per fluorophore.
//' @param lifted Numeric matrix, events x fluorophores, the amount removed
//'   from each target before the first negativity decision, or NULL.
//' @param priority Numeric vector, one number in 0 to 1 per event: the
//'   events' fixed random order.
//' @param min_negative int, fewest negative events a target is fitted on.
//' @param max_events int, size of the subsample.
//' @param max_passes int, most passes per target.
//' @param mask_tolerance double, share of the negative events that may
//'   change sides for the target to be settled.
//' @param n_lambda int, penalties on the path.
//' @param lambda_min_ratio double, smallest penalty as a share of the
//'   largest.
//' @param margin_frac double, share of the best held-out error reduction
//'   given up for a sparser fit.
//' @param refit bool, refit the selection by least squares.
//' @param tolerance,max_coefficient double, coefficients smaller than the
//'   first or larger than the second are set to zero.
//' @param cd_tol double, the duality gap the path is solved to (see
//'   `fix_lasso_gap_path_rcpp()`).
//' @param cd_max_iter int, most sweeps per penalty.
//' @param key_base,order_turn double, the turn of the fixed order for
//'   target `t` (0-based) is `( key_base + t ) * order_turn`.
//' @param n_threads int, OpenMP threads.
//'
//' @return A list: `beta`, `share` and `span` (source x target): the
//'   coefficients after the size limits, the share of the fits that keep
//'   each, and each kept source's range over the target's negative events;
//'   and `status`, per target 0 when fitted, 1 with too few negative events
//'   (its column is zero) and 2 when the caller must fit the target.
//'
//' @export
// [[Rcpp::export]]
List fix_glasso_targets_rcpp(
    NumericMatrix u, NumericMatrix tm, Nullable<NumericMatrix> lifted, NumericVector priority,
    int min_negative, int max_events, int max_passes, double mask_tolerance, int n_lambda,
    double lambda_min_ratio, double margin_frac, bool refit, double tolerance, double max_coefficient,
    double cd_tol, int cd_max_iter, double key_base, double order_turn, int n_threads = 1 ) {

  const int f = u.ncol();
  if ( tm.nrow() != u.nrow() || tm.ncol() != f ) stop( "u and tm must have the same dimensions." );
  if ( priority.size() != u.nrow() ) stop( "priority must have one entry per event." );
  if ( f < 2 || n_lambda < 1 || max_events < 4 ) stop( "At least two fluorophores, one penalty and four events are needed." );

  const double* lift = nullptr;
  NumericMatrix lift_mat;
  if ( lifted.isNotNull() ) {
    lift_mat = as<NumericMatrix>( lifted.get() );
    if ( lift_mat.nrow() != u.nrow() || lift_mat.ncol() != f ) stop( "u and lifted must have the same dimensions." );
    lift = lift_mat.begin();
  }

  // source x target as R reads them: column t holds the sources into target t
  NumericMatrix beta( f, f ), share( f, f ), span( f, f );
  IntegerVector status( f );

  LassoJob job{ u.begin(), tm.begin(), lift, priority.begin(), u.nrow(), f, min_negative, max_events, max_passes,
                mask_tolerance, n_lambda, lambda_min_ratio, margin_frac, refit ? 1 : 0, tolerance, max_coefficient,
                cd_tol, cd_max_iter, key_base, order_turn, beta.begin(), share.begin(), span.begin(),
                status.begin() };

  // The workers touch no R API: they read the inputs and write distinct
  // columns of the outputs through raw pointers.
  std::atomic<int> next( 0 );
#ifdef _OPENMP
  omp_set_num_threads( std::max( 1, std::min( n_threads, f ) ) );
#endif
#pragma omp parallel
{
  run_lasso( job, next );
}

  return List::create( _["beta"] = beta, _["share"] = share, _["span"] = span, _["status"] = status );
}
