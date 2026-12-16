#include <vector>
#include <string>
#include <cmath>
#include <random>
#include <algorithm>
#include <limits>
#include <sstream>
#include <iomanip>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Lapack.h>

namespace {

enum NodeType {
    OP_ADD = 0, OP_SUB, OP_MUL, OP_AQ,
    OP_SQRT, OP_LOG,
    VAR_NODE, CONST_NODE
};

struct Node {
    NodeType type;
    int var_idx;
    double val;
};

struct Tree {
    std::vector<Node> nodes;
};

struct Individual {
    std::vector<Tree> genes;
    std::vector<double> beta;
    double rmse = 1e30;
    double fitness = 1e30;
    int total_nodes = 0;
};

inline int arity(NodeType t) {
    if (t == OP_ADD || t == OP_SUB || t == OP_MUL || t == OP_AQ) return 2;
    if (t == OP_SQRT || t == OP_LOG) return 1;
    return 0;
}

int subtree_end(const std::vector<Node>& nodes, int start) {
    int need = 1;
    int i = start;
    int sz = static_cast<int>(nodes.size());
    while (need > 0 && i < sz) {
        need += arity(nodes[i].type) - 1;
        ++i;
    }
    return i;
}

int tree_depth_rec(const std::vector<Node>& nodes, int& idx) {
    const Node& nd = nodes[idx++];
    int a = arity(nd.type);
    if (a == 0) return 0;
    int max_child_d = 0;
    for (int i = 0; i < a; ++i) {
        int d = tree_depth_rec(nodes, idx);
        if (d > max_child_d) max_child_d = d;
    }
    return 1 + max_child_d;
}

int get_tree_depth(const std::vector<Node>& nodes) {
    if (nodes.empty()) return 0;
    int idx = 0;
    return tree_depth_rec(nodes, idx);
}

void build_random_tree(std::vector<Node>& nodes, int depth, int max_depth,
                       int n_vars, std::mt19937& rng) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    if (depth >= max_depth || (depth > 0 && u01(rng) < 0.40)) {
        if (u01(rng) < 0.85) {
            std::uniform_int_distribution<int> vdist(0, n_vars - 1);
            nodes.push_back({VAR_NODE, vdist(rng), 0.0});
        } else {
            std::uniform_real_distribution<double> cdist(-2.0, 2.0);
            nodes.push_back({CONST_NODE, -1, cdist(rng)});
        }
        return;
    }
    std::uniform_int_distribution<int> opdist(0, 5);
    NodeType op = static_cast<NodeType>(opdist(rng));
    nodes.push_back({op, -1, 0.0});
    int a = arity(op);
    for (int i = 0; i < a; ++i) {
        build_random_tree(nodes, depth + 1, max_depth, n_vars, rng);
    }
}

void subtree_crossover(Tree& t1, const Tree& t2, int max_depth_limit, std::mt19937& rng) {
    if (t1.nodes.empty() || t2.nodes.empty()) return;

    std::uniform_int_distribution<int> d1(0, static_cast<int>(t1.nodes.size()) - 1);
    std::uniform_int_distribution<int> d2(0, static_cast<int>(t2.nodes.size()) - 1);

    int i1 = d1(rng);
    int i2 = d2(rng);
    int e1 = subtree_end(t1.nodes, i1);
    int e2 = subtree_end(t2.nodes, i2);

    std::vector<Node> candidate;
    candidate.reserve(t1.nodes.size() - static_cast<std::size_t>(e1 - i1) +
                      static_cast<std::size_t>(e2 - i2));
    candidate.insert(candidate.end(), t1.nodes.begin(), t1.nodes.begin() + i1);
    candidate.insert(candidate.end(), t2.nodes.begin() + i2, t2.nodes.begin() + e2);
    candidate.insert(candidate.end(), t1.nodes.begin() + e1, t1.nodes.end());

    if (get_tree_depth(candidate) <= max_depth_limit) {
        t1.nodes = std::move(candidate);
    }
}

void subtree_mutate(Tree& t, int max_depth, int max_depth_limit,
                    int n_vars, std::mt19937& rng) {
    if (t.nodes.empty()) return;

    std::uniform_int_distribution<int> d1(0, static_cast<int>(t.nodes.size()) - 1);
    int i1 = d1(rng);
    int e1 = subtree_end(t.nodes, i1);

    std::vector<Node> replacement;
    int mut_depth = std::max(1, max_depth - 1);
    build_random_tree(replacement, 0, mut_depth, n_vars, rng);

    std::vector<Node> candidate;
    candidate.reserve(t.nodes.size() - static_cast<std::size_t>(e1 - i1) + replacement.size());
    candidate.insert(candidate.end(), t.nodes.begin(), t.nodes.begin() + i1);
    candidate.insert(candidate.end(), replacement.begin(), replacement.end());
    candidate.insert(candidate.end(), t.nodes.begin() + e1, t.nodes.end());

    if (get_tree_depth(candidate) <= max_depth_limit) {
        t.nodes = std::move(candidate);
    }
}

void point_mutate(Tree& t, int n_vars, std::mt19937& rng) {
    if (t.nodes.empty()) return;
    std::uniform_int_distribution<int> d1(0, static_cast<int>(t.nodes.size()) - 1);
    Node& nd = t.nodes[d1(rng)];
    int a = arity(nd.type);
    if (a == 2) {
        std::uniform_int_distribution<int> binop(0, 3);
        nd.type = static_cast<NodeType>(binop(rng));
    } else if (a == 1) {
        nd.type = (nd.type == OP_SQRT) ? OP_LOG : OP_SQRT;
    } else {
        if (nd.type == VAR_NODE) {
            std::uniform_int_distribution<int> vdist(0, n_vars - 1);
            nd.var_idx = vdist(rng);
        } else {
            std::normal_distribution<double> ndist(0.0, 0.25);
            nd.val += ndist(rng);
        }
    }
}

double eval_tree_rec(const std::vector<Node>& nodes, int& idx,
                     const double* X, int n_obs, int row) {
    const Node& nd = nodes[idx++];
    switch (nd.type) {
        case VAR_NODE:   return X[nd.var_idx * n_obs + row];
        case CONST_NODE: return nd.val;
        case OP_ADD: {
            double l = eval_tree_rec(nodes, idx, X, n_obs, row);
            double r = eval_tree_rec(nodes, idx, X, n_obs, row);
            return l + r;
        }
        case OP_SUB: {
            double l = eval_tree_rec(nodes, idx, X, n_obs, row);
            double r = eval_tree_rec(nodes, idx, X, n_obs, row);
            return l - r;
        }
        case OP_MUL: {
            double l = eval_tree_rec(nodes, idx, X, n_obs, row);
            double r = eval_tree_rec(nodes, idx, X, n_obs, row);
            return l * r;
        }
        case OP_AQ: {
            double l = eval_tree_rec(nodes, idx, X, n_obs, row);
            double r = eval_tree_rec(nodes, idx, X, n_obs, row);
            return l / std::sqrt(1.0 + r * r);
        }
        case OP_SQRT: {
            double c = eval_tree_rec(nodes, idx, X, n_obs, row);
            return std::sqrt(std::abs(c));
        }
        case OP_LOG: {
            double c = eval_tree_rec(nodes, idx, X, n_obs, row);
            return std::log(std::abs(c) + 1.0);
        }
    }
    return 0.0;
}

std::string tree_to_string_rec(const std::vector<Node>& nodes, int& idx,
                               const std::vector<std::string>& var_names) {
    const Node& nd = nodes[idx++];
    if (nd.type == VAR_NODE) return var_names[nd.var_idx];
    if (nd.type == CONST_NODE) {
        std::ostringstream oss;
        oss << std::setprecision(15) << nd.val;
        return oss.str();
    }
    if (nd.type == OP_SQRT) {
        return "sqrt(abs(" + tree_to_string_rec(nodes, idx, var_names) + "))";
    }
    if (nd.type == OP_LOG) {
        return "log(abs(" + tree_to_string_rec(nodes, idx, var_names) + ") + 1)";
    }
    std::string l = tree_to_string_rec(nodes, idx, var_names);
    std::string r = tree_to_string_rec(nodes, idx, var_names);
    if (nd.type == OP_ADD) return "(" + l + " + " + r + ")";
    if (nd.type == OP_SUB) return "(" + l + " - " + r + ")";
    if (nd.type == OP_MUL) return "(" + l + " * " + r + ")";
    return "(" + l + " / sqrt(1 + (" + r + ")^2))";
}

// Ridge-regularized SVD least squares via LAPACK dgelsd_
bool solve_ridge_lapack(const std::vector<double>& Phi, const double* y,
                        int m, int n, double lambda, std::vector<double>& beta) {
    int n_pen = (lambda > 0.0) ? (n - 1) : 0;
    int m_aug = m + n_pen;
    int nrhs = 1;
    int lda = m_aug;
    int ldb = std::max(m_aug, n);

    std::vector<double> A(static_cast<std::size_t>(m_aug) * static_cast<std::size_t>(n), 0.0);
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            A[col * m_aug + row] = Phi[col * m + row];
        }
    }
    if (n_pen > 0) {
        double sqrt_lam = std::sqrt(lambda);
        for (int g = 0; g < n_pen; ++g) {
            int col = g + 1;
            int row = m + g;
            A[col * m_aug + row] = sqrt_lam;
        }
    }

    std::vector<double> b(ldb, 0.0);
    for (int i = 0; i < m; ++i) b[i] = y[i];

    int min_mn = std::min(m_aug, n);
    std::vector<double> s(min_mn, 0.0);
    double rcond = 1e-10;
    int rank = 0;
    int info = 0;

    int lwork = -1;
    double work_query = 0.0;
    int iwork_query = 0;
    F77_CALL(dgelsd)(&m_aug, &n, &nrhs, A.data(), &lda, b.data(), &ldb,
                     s.data(), &rcond, &rank, &work_query, &lwork,
                     &iwork_query, &info);
    if (info != 0) return false;

    lwork = static_cast<int>(work_query) + 1;
    int liwork = std::max(1, iwork_query);
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);

    F77_CALL(dgelsd)(&m_aug, &n, &nrhs, A.data(), &lda, b.data(), &ldb,
                     s.data(), &rcond, &rank, work.data(), &lwork,
                     iwork.data(), &info);
    if (info != 0) return false;

    beta.assign(b.begin(), b.begin() + n);
    for (int c = 0; c < n; ++c) {
        if (!std::isfinite(beta[c])) return false;
    }
    return true;
}

// Exact Ridge hat-matrix diagonal h_ii and effective degrees of freedom df = sum(h_ii)
bool compute_hat_diag(const std::vector<double>& Phi, int m, int n_cols,
                      double lambda, std::vector<double>& h_diag, double& df_eff) {
    std::vector<double> M(static_cast<std::size_t>(n_cols) * static_cast<std::size_t>(n_cols), 0.0);
    for (int c1 = 0; c1 < n_cols; ++c1) {
        for (int c2 = c1; c2 < n_cols; ++c2) {
            double acc = 0.0;
            for (int i = 0; i < m; ++i) {
                acc += Phi[c1 * m + i] * Phi[c2 * m + i];
            }
            M[c1 * n_cols + c2] = acc;
            M[c2 * n_cols + c1] = acc;
        }
    }
    M[0] += 1e-10;
    for (int c = 1; c < n_cols; ++c) {
        M[c * n_cols + c] += std::max(lambda, 1e-10);
    }

    std::vector<double> inv(static_cast<std::size_t>(n_cols) * static_cast<std::size_t>(n_cols), 0.0);
    for (int i = 0; i < n_cols; ++i) inv[i * n_cols + i] = 1.0;

    for (int col = 0; col < n_cols; ++col) {
        int piv = col;
        double max_val = std::abs(M[col * n_cols + col]);
        for (int r = col + 1; r < n_cols; ++r) {
            double v = std::abs(M[r * n_cols + col]);
            if (v > max_val) { max_val = v; piv = r; }
        }
        if (max_val < 1e-14 || !std::isfinite(max_val)) return false;

        if (piv != col) {
            for (int c = 0; c < n_cols; ++c) {
                std::swap(M[col * n_cols + c], M[piv * n_cols + c]);
                std::swap(inv[col * n_cols + c], inv[piv * n_cols + c]);
            }
        }
        double diag = M[col * n_cols + col];
        for (int c = 0; c < n_cols; ++c) {
            M[col * n_cols + c] /= diag;
            inv[col * n_cols + c] /= diag;
        }
        for (int r = 0; r < n_cols; ++r) {
            if (r == col) continue;
            double factor = M[r * n_cols + col];
            for (int c = 0; c < n_cols; ++c) {
                M[r * n_cols + c] -= factor * M[col * n_cols + c];
                inv[r * n_cols + c] -= factor * inv[col * n_cols + c];
            }
        }
    }

    h_diag.assign(m, 0.0);
    df_eff = 0.0;
    for (int i = 0; i < m; ++i) {
        double hi = 0.0;
        for (int c1 = 0; c1 < n_cols; ++c1) {
            double p1 = Phi[c1 * m + i];
            double tmp = 0.0;
            for (int c2 = 0; c2 < n_cols; ++c2) {
                tmp += inv[c1 * n_cols + c2] * Phi[c2 * m + i];
            }
            hi += p1 * tmp;
        }
        if (!std::isfinite(hi)) return false;
        hi = std::max(0.0, std::min(hi, 0.99));
        h_diag[i] = hi;
        df_eff += hi;
    }
    return true;
}

void evaluate_individual(Individual& ind, const double* X, const double* y,
                         int n_obs, double parsimony, double lambda,
                         int fitness_type, const std::vector<int>& group_ids,
                         int n_groups, double huber_delta) {
    int n_genes = static_cast<int>(ind.genes.size());
    int n_cols = n_genes + 1;
    std::vector<double> Phi(static_cast<std::size_t>(n_obs) * static_cast<std::size_t>(n_cols), 1.0);

    int total_nodes = 0;
    bool valid = true;
    for (int g = 0; g < n_genes; ++g) {
        total_nodes += static_cast<int>(ind.genes[g].nodes.size());
        for (int i = 0; i < n_obs; ++i) {
            int idx = 0;
            double val = eval_tree_rec(ind.genes[g].nodes, idx, X, n_obs, i);
            if (!std::isfinite(val) || std::abs(val) > 1e12) {
                valid = false;
                break;
            }
            Phi[(g + 1) * n_obs + i] = val;
        }
        if (!valid) break;
    }

    ind.total_nodes = total_nodes;
    if (!valid) {
        ind.rmse = 1e30;
        ind.fitness = 1e30;
        return;
    }

    if (!solve_ridge_lapack(Phi, y, n_obs, n_cols, lambda, ind.beta)) {
        ind.rmse = 1e30;
        ind.fitness = 1e30;
        return;
    }

    std::vector<double> resid(n_obs, 0.0);
    double sse = 0.0;
    for (int i = 0; i < n_obs; ++i) {
        double pred = ind.beta[0];
        for (int g = 0; g < n_genes; ++g) {
            pred += ind.beta[g + 1] * Phi[(g + 1) * n_obs + i];
        }
        double err = y[i] - pred;
        resid[i] = err;
        sse += err * err;
    }
    ind.rmse = std::sqrt(sse / static_cast<double>(n_obs));
    double pen = parsimony * static_cast<double>(total_nodes);

    if (fitness_type == 6) {
        ind.fitness = ind.rmse + pen;
        return;
    }

    if (fitness_type == 1 || fitness_type == 2 || fitness_type == 3) {
        std::vector<double> h_diag;
        double df_eff = static_cast<double>(n_cols);
        bool hat_ok = compute_hat_diag(Phi, n_obs, n_cols, lambda, h_diag, df_eff);
        if (!hat_ok) {
            ind.fitness = 1e30;
            return;
        }

        if (fitness_type == 1) {
            double denom = std::max(0.1, 1.0 - df_eff / static_cast<double>(n_obs));
            ind.fitness = (ind.rmse / denom) + pen;
            return;
        } else if (fitness_type == 2) {
            double press = 0.0;
            for (int i = 0; i < n_obs; ++i) {
                double e_loo = resid[i] / std::max(0.05, 1.0 - h_diag[i]);
                press += e_loo * e_loo;
            }
            double rmse_loo = std::sqrt(press / static_cast<double>(n_obs));
            ind.fitness = rmse_loo + pen;
            return;
        } else {
            double n_d = static_cast<double>(n_obs);
            double k_eff = df_eff + 1.0;
            double aicc = n_d * std::log(sse / n_d + 1e-12) + 2.0 * k_eff +
                          (2.0 * k_eff * (k_eff + 1.0)) / std::max(1.0, n_d - k_eff - 1.0);
            ind.fitness = aicc + pen;
            return;
        }
    }

    if (fitness_type == 4) {
        if (n_groups > 1 && static_cast<int>(group_ids.size()) == n_obs) {
            std::vector<double> g_sse(n_groups, 0.0);
            std::vector<int> g_cnt(n_groups, 0);
            for (int i = 0; i < n_obs; ++i) {
                int gid = group_ids[i];
                if (gid >= 0 && gid < n_groups) {
                    g_sse[gid] += resid[i] * resid[i];
                    g_cnt[gid] += 1;
                }
            }
            std::vector<double> g_rmse;
            g_rmse.reserve(n_groups);
            for (int g = 0; g < n_groups; ++g) {
                if (g_cnt[g] > 0) {
                    g_rmse.push_back(std::sqrt(g_sse[g] / static_cast<double>(g_cnt[g])));
                }
            }
            double sd_g = 0.0;
            if (g_rmse.size() > 1) {
                double mean_g = 0.0;
                for (double v : g_rmse) mean_g += v;
                mean_g /= static_cast<double>(g_rmse.size());
                double var_g = 0.0;
                for (double v : g_rmse) var_g += (v - mean_g) * (v - mean_g);
                sd_g = std::sqrt(var_g / static_cast<double>(g_rmse.size() - 1));
            }
            ind.fitness = ind.rmse + 0.5 * sd_g + pen;
        } else {
            ind.fitness = ind.rmse + pen;
        }
        return;
    }

    if (fitness_type == 5) {
        double d2 = huber_delta * huber_delta;
        double sum_h = 0.0;
        for (int i = 0; i < n_obs; ++i) {
            double r = resid[i] / huber_delta;
            sum_h += 2.0 * d2 * (std::sqrt(1.0 + r * r) - 1.0);
        }
        ind.fitness = std::sqrt(sum_h / static_cast<double>(n_obs)) + pen;
        return;
    }

    ind.fitness = ind.rmse + pen;
}

Individual make_constant_fallback(int n_genes, double mean_y, double rmse_y) {
    Individual fb;
    fb.genes.resize(n_genes);
    for (int g = 0; g < n_genes; ++g) {
        fb.genes[g].nodes.push_back({CONST_NODE, -1, 0.0});
    }
    fb.beta.assign(static_cast<std::size_t>(n_genes + 1), 0.0);
    fb.beta[0] = mean_y;
    fb.rmse = rmse_y;
    fb.fitness = 1e29;
    fb.total_nodes = n_genes;
    return fb;
}

} // anonymous namespace

extern "C" SEXP C_gp_fit(SEXP X_s, SEXP y_s, SEXP pop_size_s, SEXP n_gen_s,
                         SEXP n_genes_s, SEXP max_depth_s, SEXP parsimony_s,
                         SEXP lambda_s, SEXP n_threads_s, SEXP seed_s,
                         SEXP fitness_type_s, SEXP groups_s) {
    int n_obs = Rf_nrows(X_s);
    int n_vars = Rf_ncols(X_s);
    if (n_obs < 2 || n_vars < 1) {
        Rf_error("X must have at least 2 rows and 1 column.");
    }

    const double* X = REAL(X_s);
    const double* y = REAL(y_s);

    int pop_size = Rf_asInteger(pop_size_s);
    int n_gen = Rf_asInteger(n_gen_s);
    int n_genes = Rf_asInteger(n_genes_s);
    int max_depth = Rf_asInteger(max_depth_s);
    double parsimony = Rf_asReal(parsimony_s);
    double lambda = Rf_asReal(lambda_s);
    int n_threads = Rf_asInteger(n_threads_s);
    int seed = Rf_asInteger(seed_s);
    int fitness_type = Rf_asInteger(fitness_type_s);

    if (pop_size < 1 || n_gen < 1 || n_genes < 1 || max_depth < 1) {
        Rf_error("pop_size, n_gen, n_genes, and max_depth must be positive integers.");
    }
    if (!std::isfinite(lambda) || lambda < 0.0) {
        Rf_error("lambda must be a finite non-negative number.");
    }
    int max_depth_limit = max_depth + 2;

    std::vector<int> group_ids;
    int n_groups = 0;
    if (groups_s != R_NilValue && Rf_length(groups_s) == n_obs) {
        const int* g_ptr = INTEGER(groups_s);
        group_ids.resize(n_obs);
        for (int i = 0; i < n_obs; ++i) {
            group_ids[i] = g_ptr[i];
            if (g_ptr[i] + 1 > n_groups) n_groups = g_ptr[i] + 1;
        }
    }

    double mean_y = 0.0;
    for (int i = 0; i < n_obs; ++i) mean_y += y[i];
    mean_y /= static_cast<double>(n_obs);
    double sse_y = 0.0;
    for (int i = 0; i < n_obs; ++i) {
        double d = y[i] - mean_y;
        sse_y += d * d;
    }
    double sd_y = std::sqrt(sse_y / static_cast<double>(std::max(1, n_obs - 1)));
    double rmse_y = std::sqrt(sse_y / static_cast<double>(n_obs));
    double huber_delta = std::max(1e-6, 0.5 * sd_y);

    SEXP dimnames = Rf_getAttrib(X_s, R_DimNamesSymbol);
    SEXP colnames = (dimnames != R_NilValue) ? VECTOR_ELT(dimnames, 1) : R_NilValue;
    std::vector<std::string> var_names(n_vars);
    for (int j = 0; j < n_vars; ++j) {
        if (colnames != R_NilValue) {
            var_names[j] = CHAR(STRING_ELT(colnames, j));
        } else {
            var_names[j] = "X" + std::to_string(j + 1);
        }
    }

    int eff_threads = (n_threads > 0) ? n_threads : 1;
#ifndef _OPENMP
    (void)eff_threads;
#endif

    std::mt19937 rng(static_cast<unsigned int>(seed));
    std::vector<Individual> pop(pop_size);

    for (int p = 0; p < pop_size; ++p) {
        pop[p].genes.resize(n_genes);
        for (int g = 0; g < n_genes; ++g) {
            build_random_tree(pop[p].genes[g].nodes, 0, max_depth, n_vars, rng);
        }
    }

    Individual best_ind = make_constant_fallback(n_genes, mean_y, rmse_y);
    std::vector<double> history_rmse(n_gen, rmse_y);

    for (int gen = 0; gen < n_gen; ++gen) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) num_threads(eff_threads)
#endif
        for (int p = 0; p < pop_size; ++p) {
            evaluate_individual(pop[p], X, y, n_obs, parsimony, lambda,
                                fitness_type, group_ids, n_groups, huber_delta);
        }

        auto best_it = std::min_element(pop.begin(), pop.end(),
            [](const Individual& a, const Individual& b) {
                return a.fitness < b.fitness;
            });
        if (best_it->fitness < best_ind.fitness &&
            static_cast<int>(best_it->beta.size()) == n_genes + 1) {
            best_ind = *best_it;
        }
        history_rmse[gen] = best_ind.rmse;

        std::vector<Individual> next_pop(pop_size);
        next_pop[0] = best_ind;

        std::uniform_int_distribution<int> pdist(0, pop_size - 1);
        std::uniform_int_distribution<int> gdist(0, n_genes - 1);
        std::uniform_real_distribution<double> u01(0.0, 1.0);

        auto tournament = [&]() -> const Individual& {
            int i1 = pdist(rng), i2 = pdist(rng), i3 = pdist(rng);
            int best = i1;
            if (pop[i2].fitness < pop[best].fitness) best = i2;
            if (pop[i3].fitness < pop[best].fitness) best = i3;
            return pop[best];
        };

        for (int p = 1; p < pop_size; ++p) {
            Individual child = tournament();
            double r_cross = u01(rng);
            if (r_cross < 0.50) {
                const Individual& parent2 = tournament();
                int g1 = gdist(rng);
                int g2 = gdist(rng);
                subtree_crossover(child.genes[g1], parent2.genes[g2], max_depth_limit, rng);
            } else if (r_cross < 0.75) {
                const Individual& parent2 = tournament();
                int g = gdist(rng);
                child.genes[g] = parent2.genes[g];
            }

            double r_mut = u01(rng);
            if (r_mut < 0.15) {
                int g = gdist(rng);
                subtree_mutate(child.genes[g], max_depth, max_depth_limit, n_vars, rng);
            } else if (r_mut < 0.28) {
                int g = gdist(rng);
                point_mutate(child.genes[g], n_vars, rng);
            }

            next_pop[p] = std::move(child);
        }
        pop = std::move(next_pop);
    }

    std::ostringstream expr_oss;
    expr_oss << std::setprecision(15) << best_ind.beta[0];
    for (int g = 0; g < n_genes; ++g) {
        int idx = 0;
        std::string g_str = tree_to_string_rec(best_ind.genes[g].nodes, idx, var_names);
        expr_oss << " + (" << best_ind.beta[g + 1] << ") * (" << g_str << ")";
    }

    SEXP res = PROTECT(Rf_allocVector(VECSXP, 4));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 4));

    SET_STRING_ELT(names, 0, Rf_mkChar("expression"));
    SET_STRING_ELT(names, 1, Rf_mkChar("beta"));
    SET_STRING_ELT(names, 2, Rf_mkChar("rmse"));
    SET_STRING_ELT(names, 3, Rf_mkChar("history_rmse"));
    Rf_setAttrib(res, R_NamesSymbol, names);

    SET_VECTOR_ELT(res, 0, Rf_mkString(expr_oss.str().c_str()));

    SEXP beta_s = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(best_ind.beta.size())));
    std::copy(best_ind.beta.begin(), best_ind.beta.end(), REAL(beta_s));
    SET_VECTOR_ELT(res, 1, beta_s);

    SET_VECTOR_ELT(res, 2, Rf_ScalarReal(best_ind.rmse));

    SEXP hist_s = PROTECT(Rf_allocVector(REALSXP, n_gen));
    std::copy(history_rmse.begin(), history_rmse.end(), REAL(hist_s));
    SET_VECTOR_ELT(res, 3, hist_s);

    UNPROTECT(4);
    return res;
}
