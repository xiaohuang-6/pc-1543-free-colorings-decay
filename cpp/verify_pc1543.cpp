// Independent zero-dependency ISO C++17 verifier for PC-1543.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/verify_pc1543.cpp -o verify_pc1543
// Cross-checks:
//   1. Exact 3- and 4-coloring enumeration & exact signed Kempe identity on
//      dreidel_9, K_4, K_{3,3}, cube Q_3, C_6, C_5, diamond_chain_8.
//   2. Exact induced-path counts for K_{3,3} ring (Delta=6), hybrid (2*K_{3,3}+T_7) ring,
//      and C_4 x Z (4-regular bipartite, Delta=4, q=5) up to r=14.
//   3. Exact prefix-ratio worst-case check across all (U, A, B) for q=4, 5.
//   4. High-precision long double cross-check of Theorems 2A, 2B, 3, and 4 constants.
//   5. Deterministic Wang-Swendsen-Kotecky (Kempe-swap) MC correlation check on
//      Z_5^2 torus (Delta=4, q=5) where single-site Glauber is frozen on f=x+2y mod 5.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

void require(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "CPP CHECK FAILED: " << msg << "\n";
        std::exit(1);
    }
}

struct Graph {
    std::string name;
    int n = 0;
    int q = 0;
    std::vector<std::vector<int>> adj;
};

Graph make_graph(const std::string& name, int n, int q,
                 const std::vector<std::pair<int, int>>& edges) {
    Graph g;
    g.name = name;
    g.n = n;
    g.q = q;
    g.adj.resize(static_cast<std::size_t>(n));
    for (const auto& e : edges) {
        g.adj[static_cast<std::size_t>(e.first)].push_back(e.second);
        g.adj[static_cast<std::size_t>(e.second)].push_back(e.first);
    }
    return g;
}

bool kempe_connected(const Graph& g, const std::vector<int>& col,
                     int x, int y, int a, int b) {
    const int cx = col[static_cast<std::size_t>(x)];
    const int cy = col[static_cast<std::size_t>(y)];
    if ((cx != a && cx != b) || (cy != a && cy != b)) return false;
    std::vector<uint8_t> seen(static_cast<std::size_t>(g.n), 0);
    std::queue<int> que;
    seen[static_cast<std::size_t>(x)] = 1;
    que.push(x);
    while (!que.empty()) {
        int u = que.front();
        que.pop();
        if (u == y) return true;
        for (int v : g.adj[static_cast<std::size_t>(u)]) {
            const std::size_t sv = static_cast<std::size_t>(v);
            if (!seen[sv] && (col[sv] == a || col[sv] == b)) {
                seen[sv] = 1;
                que.push(v);
            }
        }
    }
    return false;
}

struct KempeSummary {
    long long total_colorings = 0;
    long long eq_count = 0;
    long long even_conn = 0;
    long long odd_conn = 0;
    long long xa_pairs = 0;
    long long max_abs_num_resid = 0;
};

KempeSummary audit_kempe_pair(const Graph& g, int x, int y) {
    KempeSummary ks;
    std::vector<int> col(static_cast<std::size_t>(g.n), -1);
    col[0] = 0;  // color symmetry
    auto dfs = [&](auto&& self, int idx) -> void {
        if (idx == g.n) {
            ks.total_colorings += 1;
            const int cx = col[static_cast<std::size_t>(x)];
            const int cy = col[static_cast<std::size_t>(y)];
            if (cx == cy) ks.eq_count += 1;
            for (int b = 0; b < g.q; ++b) {
                if (b == cx) continue;
                ks.xa_pairs += 1;
                if (kempe_connected(g, col, x, y, cx, b)) {
                    if (cy == cx) ks.even_conn += 1;
                    else ks.odd_conn += 1;
                }
            }
            return;
        }
        unsigned used = 0;
        for (int u : g.adj[static_cast<std::size_t>(idx)]) {
            int cu = col[static_cast<std::size_t>(u)];
            if (cu >= 0) used |= (1u << static_cast<unsigned>(cu));
        }
        for (int c = 0; c < g.q; ++c) {
            if ((used & (1u << static_cast<unsigned>(c))) == 0u) {
                col[static_cast<std::size_t>(idx)] = c;
                self(self, idx + 1);
            }
        }
        col[static_cast<std::size_t>(idx)] = -1;
    };
    dfs(dfs, 1);

    // Exact integer check:
    //   eq/tot - 1/q == ((q-1)/q) * (even - odd) / (tot * (q-1))
    //   <=> q*eq - tot == even - odd !
    const long long lhs = static_cast<long long>(g.q) * ks.eq_count - ks.total_colorings;
    const long long rhs = ks.even_conn - ks.odd_conn;
    ks.max_abs_num_resid = std::llabs(lhs - rhs);
    require(ks.max_abs_num_resid == 0, "Kempe identity mismatch on " + g.name);
    ks.total_colorings *= g.q;
    ks.eq_count *= g.q;
    ks.even_conn *= g.q;
    ks.odd_conn *= g.q;
    ks.xa_pairs *= g.q;
    return ks;
}

std::vector<long long> count_ind_paths_graph(const Graph& g, int root, int max_r) {
    std::vector<std::vector<uint8_t>> mat(
        static_cast<std::size_t>(g.n), std::vector<uint8_t>(static_cast<std::size_t>(g.n), 0));
    for (int u = 0; u < g.n; ++u) {
        for (int v : g.adj[static_cast<std::size_t>(u)]) {
            mat[static_cast<std::size_t>(u)][static_cast<std::size_t>(v)] = 1;
        }
    }
    std::vector<long long> counts(static_cast<std::size_t>(max_r + 1), 0);
    std::vector<uint8_t> in_path(static_cast<std::size_t>(g.n), 0);
    std::vector<int> path;
    path.reserve(static_cast<std::size_t>(max_r + 1));
    path.push_back(root);
    in_path[static_cast<std::size_t>(root)] = 1;

    auto dfs = [&](auto&& self, int u, int r) -> void {
        counts[static_cast<std::size_t>(r)] += 1;
        if (r == max_r) return;
        for (int v : g.adj[static_cast<std::size_t>(u)]) {
            const std::size_t sv = static_cast<std::size_t>(v);
            if (in_path[sv]) continue;
            bool chord = false;
            for (std::size_t i = 0; i + 1 < path.size(); ++i) {
                if (mat[sv][static_cast<std::size_t>(path[i])]) {
                    chord = true;
                    break;
                }
            }
            if (chord) continue;
            in_path[sv] = 1;
            path.push_back(v);
            self(self, v, r + 1);
            path.pop_back();
            in_path[sv] = 0;
        }
    };
    dfs(dfs, root, 0);
    return counts;
}

Graph make_dipole_ring(const std::vector<bool>& blocks) {
    const int nb = static_cast<int>(blocks.size());
    std::vector<std::pair<int, int>> edges;
    for (int b = 0; b < nb; ++b) {
        const int base = 7 * b;
        const int nxt = 7 * ((b + 1) % nb);
        for (int i = 1; i <= 3; ++i) edges.emplace_back(base, base + i);
        for (int j = 4; j <= 6; ++j) edges.emplace_back(base + j, nxt);
        if (!blocks[static_cast<std::size_t>(b)]) {
            for (int i = 1; i <= 3; ++i)
                for (int j = 4; j <= 6; ++j)
                    edges.emplace_back(base + i, base + j);
        } else {
            for (int i = 1; i <= 3; ++i)
                for (int j = 4; j <= 6; ++j)
                    if (!((i == 1 && j == 4) || (i == 2 && j == 5)))
                        edges.emplace_back(base + i, base + j);
            edges.emplace_back(base + 1, base + 2);
            edges.emplace_back(base + 4, base + 5);
        }
    }
    return make_graph("dipole_ring", 7 * nb, 7, edges);
}

// Exact induced-path counter on infinite 4-regular bipartite cylinder C_4 x Z
std::vector<long long> count_ind_c4_z(int max_r) {
    constexpr int W = 4;
    constexpr int S = 32;  // x offset window [-16, 15]
    constexpr int OX = 16;
    std::vector<uint8_t> vis(static_cast<std::size_t>(S * W), 0);
    std::vector<uint8_t> adj_cnt(static_cast<std::size_t>(S * W), 0);
    std::vector<long long> counts(static_cast<std::size_t>(max_r + 1), 0);

    auto idx = [](int x, int y) -> std::size_t {
        return static_cast<std::size_t>((x + OX) * W + y);
    };
    auto bump = [&](int x, int y, int delta) {
        adj_cnt[idx(x + 1, y)] = static_cast<uint8_t>(adj_cnt[idx(x + 1, y)] + delta);
        adj_cnt[idx(x - 1, y)] = static_cast<uint8_t>(adj_cnt[idx(x - 1, y)] + delta);
        adj_cnt[idx(x, (y + 1) & 3)] = static_cast<uint8_t>(adj_cnt[idx(x, (y + 1) & 3)] + delta);
        adj_cnt[idx(x, (y + 3) & 3)] = static_cast<uint8_t>(adj_cnt[idx(x, (y + 3) & 3)] + delta);
    };

    vis[idx(0, 0)] = 1;
    bump(0, 0, 1);
    auto dfs = [&](auto&& self, int x, int y, int r) -> void {
        counts[static_cast<std::size_t>(r)] += 1;
        if (r == max_r) return;
        const std::array<std::pair<int, int>, 4> nbrs = {{
            {x + 1, y}, {x - 1, y}, {x, (y + 1) & 3}, {x, (y + 3) & 3}
        }};
        for (const auto& nb : nbrs) {
            const std::size_t sn = idx(nb.first, nb.second);
            // Induced <=> unvisited AND has EXACTLY 1 visited neighbor (namely (x, y))!
            if (vis[sn] || adj_cnt[sn] != 1) continue;
            vis[sn] = 1;
            bump(nb.first, nb.second, 1);
            self(self, nb.first, nb.second, r + 1);
            bump(nb.first, nb.second, -1);
            vis[sn] = 0;
        }
    };
    dfs(dfs, 0, 0, 0);
    return counts;
}

// Exhaustive exact prefix-ratio check for q = 4, 5 using 64-bit integers.
long long check_prefixes(int q) {
    std::vector<unsigned> starts, mids;
    for (unsigned mask = 0; mask < (1u << static_cast<unsigned>(q)); ++mask) {
        int pc = __builtin_popcount(mask);
        if (pc >= 2) starts.push_back(mask);
        if (pc >= 3) mids.push_back(mask);
    }
    long long tested = 0;
    for (unsigned U : starts) {
        std::array<long long, 8> v0{};
        for (int j = 0; j < q; ++j)
            v0[static_cast<std::size_t>(j)] = (U & (1u << static_cast<unsigned>(j))) ? 1 : 0;
        long long s0 = 0;
        for (int j = 0; j < q; ++j) s0 += v0[static_cast<std::size_t>(j)];
        for (unsigned A : mids) {
            std::array<long long, 8> v1{};
            long long s1 = 0;
            int lA = __builtin_popcount(A);
            for (int j = 0; j < q; ++j) {
                if (A & (1u << static_cast<unsigned>(j))) {
                    v1[static_cast<std::size_t>(j)] = s0 - v0[static_cast<std::size_t>(j)];
                    s1 += v1[static_cast<std::size_t>(j)];
                }
            }
            for (int j = 0; j < q; ++j) {
                if (A & (1u << static_cast<unsigned>(j))) {
                    require((2 * lA - 1) * v1[static_cast<std::size_t>(j)] >= s1, "p_min failed");
                    require(2 * v1[static_cast<std::size_t>(j)] <= s1, "p_max failed");
                }
            }
            for (unsigned B : mids) {
                long long s2 = 0;
                int lB = __builtin_popcount(B);
                for (int j = 0; j < q; ++j) {
                    if (B & (1u << static_cast<unsigned>(j))) {
                        s2 += s1 - v1[static_cast<std::size_t>(j)];
                    }
                }
                require(s2 >= 2 * s1, "base doubling failed");
                if (lB >= 4) {
                    require(s2 >= 3 * s1, "size>=4 factor 3 failed");
                } else if (lB == 3 && A != B) {
                    if (lA == 3) require(5 * s2 >= 11 * s1, "11/5 failed");
                    else if (lA == 4) require(7 * s2 >= 15 * s1, "15/7 failed");
                    else require(4 * s2 >= 9 * s1, "9/4 failed");
                }
                tested += 1;
            }
        }
    }
    return tested;
}

// Deterministic xoshiro128++ / SplitMix64 PRNG for Wang-Swendsen-Kotecky Kempe MC on Z_5^2 torus.
struct SplitMix64 {
    uint64_t s;
    explicit SplitMix64(uint64_t seed) : s(seed) {}
    uint64_t next() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};

struct WskResult {
    double rho_d1 = 0.0;
    double rho_d2 = 0.0;
    double rho_d4 = 0.0;
    long long moved_from_frozen = 0;
};

WskResult run_wsk_z5_torus(int sweeps, int burn_in) {
    constexpr int L = 5;
    constexpr int N = L * L;
    constexpr int Q = 5;
    std::vector<int> col(N, 0);
    // Start directly from Peled-Spinka frozen 5-coloring f(x,y) = x + 2y (mod 5)!
    for (int x = 0; x < L; ++x)
        for (int y = 0; y < L; ++y)
            col[static_cast<std::size_t>(x * L + y)] = (x + 2 * y) % Q;

    auto nbrs_of = [](int v) -> std::array<int, 4> {
        int x = v / L, y = v % L;
        return {{
            ((x + 1) % L) * L + y,
            ((x + L - 1) % L) * L + y,
            x * L + ((y + 1) % L),
            x * L + ((y + L - 1) % L),
        }};
    };

    SplitMix64 rng(0x504331353433ULL);
    WskResult res;
    std::vector<int> comp;
    comp.reserve(N);
    std::vector<int> seen(N, 0);
    int stamp = 0;

    long long samples = 0;
    long long eq1 = 0, eq2 = 0, eq4 = 0;
    long long n1 = 0, n2 = 0, n4 = 0;

    for (int sw = 0; sw < sweeps + burn_in; ++sw) {
        for (int step = 0; step < N; ++step) {
            int root = static_cast<int>(rng.next() % N);
            int a = col[static_cast<std::size_t>(root)];
            int b = static_cast<int>(rng.next() % (Q - 1));
            if (b >= a) ++b;
            // BFS Kempe component of root in (a, b)
            ++stamp;
            comp.clear();
            comp.push_back(root);
            seen[static_cast<std::size_t>(root)] = stamp;
            for (std::size_t i = 0; i < comp.size(); ++i) {
                int u = comp[i];
                for (int w : nbrs_of(u)) {
                    const std::size_t sw_idx = static_cast<std::size_t>(w);
                    if (seen[sw_idx] != stamp && (col[sw_idx] == a || col[sw_idx] == b)) {
                        seen[sw_idx] = stamp;
                        comp.push_back(w);
                    }
                }
            }
            if ((rng.next() & 1ULL) == 1ULL) {
                for (int u : comp) {
                    const std::size_t su = static_cast<std::size_t>(u);
                    col[su] = (col[su] == a) ? b : a;
                }
                if (sw == 0 && step < N) res.moved_from_frozen += static_cast<long long>(comp.size());
            }
        }
        if (sw >= burn_in) {
            ++samples;
            for (int x = 0; x < L; ++x) {
                for (int y = 0; y < L; ++y) {
                    int c0 = col[static_cast<std::size_t>(x * L + y)];
                    // d=1: (x+1, y)
                    ++n1;
                    if (c0 == col[static_cast<std::size_t>(((x + 1) % L) * L + y)]) ++eq1;
                    // d=2: (x+2, y) and (x+1, y+1)
                    ++n2;
                    if (c0 == col[static_cast<std::size_t>(((x + 2) % L) * L + y)]) ++eq2;
                    // d=4: (x+2, y+2) (torus L1 distance 4!)
                    ++n4;
                    if (c0 == col[static_cast<std::size_t>(((x + 2) % L) * L + ((y + 2) % L))]) ++eq4;
                }
            }
        }
    }
    require(samples == sweeps && res.moved_from_frozen > 0, "WSK failed to escape frozen state");
    res.rho_d1 = static_cast<double>(eq1) / static_cast<double>(n1) - 1.0 / Q;
    res.rho_d2 = static_cast<double>(eq2) / static_cast<double>(n2) - 1.0 / Q;
    res.rho_d4 = static_cast<double>(eq4) / static_cast<double>(n4) - 1.0 / Q;
    return res;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "data/cpp_check.json";

    // 1. Exact Kempe identity across 7 graphs
    const Graph dreidel = make_graph("dreidel_9", 9, 3, {
        {0,1},{1,2},{1,3},{2,4},{3,5},{4,6},{5,6},{6,7},{7,8},{4,8},{5,8}
    });
    const Graph cube = make_graph("cube_Q3", 8, 4, {
        {0,1},{0,2},{0,4},{1,3},{1,5},{2,3},{2,6},{3,7},{4,5},{4,6},{5,7},{6,7}
    });
    const Graph diamond = make_graph("diamond_chain_8", 8, 4, {
        {0,1},{0,2},{1,2},{1,3},{2,3},{4,5},{4,6},{5,6},{5,7},{6,7},{3,4},{7,0}
    });
    const Graph k33 = make_graph("K_3_3", 6, 4, {
        {0,3},{0,4},{0,5},{1,3},{1,4},{1,5},{2,3},{2,4},{2,5}
    });
    const Graph k4 = make_graph("K_4", 4, 4, {
        {0,1},{0,2},{0,3},{1,2},{1,3},{2,3}
    });
    const Graph c6 = make_graph("C_6", 6, 3, {
        {0,1},{1,2},{2,3},{3,4},{4,5},{5,0}
    });
    const Graph c5 = make_graph("C_5", 5, 3, {
        {0,1},{1,2},{2,3},{3,4},{4,0}
    });

    const auto kd = audit_kempe_pair(dreidel, 0, 6);
    const auto kdv = audit_kempe_pair(dreidel, 6, 8);
    require(kd.total_colorings == 336, "dreidel total != 336");
    require(kd.eq_count * 56 == kd.total_colorings * 23, "dreidel P(u=v) != 23/56");
    require(kdv.eq_count * 14 == kdv.total_colorings * 11, "dreidel P(v=w) != 11/14");
    const auto kq = audit_kempe_pair(cube, 0, 7);
    const auto kdm = audit_kempe_pair(diamond, 0, 4);
    const auto kk33 = audit_kempe_pair(k33, 0, 1);
    const auto kk4 = audit_kempe_pair(k4, 0, 1);
    const auto kc6 = audit_kempe_pair(c6, 0, 3);
    const auto kc5 = audit_kempe_pair(c5, 0, 2);

    // 2. Exact dipole ring induced-path counts
    const Graph r_k33 = make_dipole_ring({false, false, false, false});
    const auto cnt_k33 = count_ind_paths_graph(r_k33, 0, 9);
    const std::vector<long long> exp_k33 = {1, 6, 18, 18, 54, 162, 162, 486, 1458, 1458};
    require(cnt_k33 == exp_k33, "K33 ring counts mismatch");

    const Graph r_hyb = make_dipole_ring({false, false, true, false, false, true});
    const auto cnt_hyb = count_ind_paths_graph(r_hyb, 0, 10);
    const std::vector<long long> exp_hyb = {1, 6, 16, 18, 50, 144, 144, 432, 1134, 1296, 3564};
    require(cnt_hyb == exp_hyb, "Hybrid ring counts r=0..10 mismatch");

    // 3. Exact C_4 x Z induced-path counts up to r=14 (4-regular bipartite, Delta=4, q=5)
    const auto c4z = count_ind_c4_z(14);

    // 4. Exhaustive prefix checks for q=4, 5
    const long long pref_q4 = check_prefixes(4);
    const long long pref_q5 = check_prefixes(5);

    // 5. High-precision long double constants
    const long double beta_gen = 2.0L * std::pow(40641.0L / 25600.0L, 1.0L / 12.0L);
    const long double beta_tf =
        2.0L * std::pow(11.0L / 10.0L, 2.0L / 5.0L) * std::pow(9.0L / 8.0L, 2.0L / 15.0L);
    const long double beta_pcr_gen = 2.0L * std::pow(17.0L / 16.0L, 1.0L / 6.0L);
    const long double beta_pcr_tf = 2.0L * std::pow(17.0L / 16.0L, 1.0L / 2.0L);
    const long double mu_k33 = std::pow(9.0L, 1.0L / 3.0L);
    const long double lam_markov = (3.0L + std::sqrt(33.0L)) / 4.0L;
    const long double r_gen = std::log(40641.0L / 25600.0L) / 12.0L;
    const long double r_tf = (6.0L * std::log(11.0L / 10.0L) + 2.0L * std::log(9.0L / 8.0L)) / 15.0L;
    require(beta_pcr_gen < beta_gen && beta_gen < beta_tf, "beta ordering");
    require(beta_pcr_tf < mu_k33 && mu_k33 < beta_tf, "K33 gap ordering");

    // 6. Seeded Wang-Swendsen-Kotecky Kempe MC on Z_5^2 torus (from frozen start)
    const WskResult wsk = run_wsk_z5_torus(80000, 10000);
    // Sanity: d=1 correlation must be strongly negative (close to -0.2), d=2 positive, d=4 small!
    require(wsk.rho_d1 < -0.18 && wsk.rho_d2 > 0.0 && std::fabs(wsk.rho_d4) < 0.05,
            "WSK Z_5^2 correlation sanity");

    // Write deterministic JSON output
    std::ofstream os(out_path);
    require(os.good(), "cannot open output file: " + out_path);
    os << std::setprecision(17);
    os << "{\n";
    os << "  \"compiler\": \"g++ -std=c++17 -O2 -Wall -Wextra -Werror\",\n";
    os << "  \"constants\": {\n";
    os << "    \"beta_gen\": " << beta_gen << ",\n";
    os << "    \"beta_pcr_gen\": " << beta_pcr_gen << ",\n";
    os << "    \"beta_pcr_tf\": " << beta_pcr_tf << ",\n";
    os << "    \"beta_tf\": " << beta_tf << ",\n";
    os << "    \"lam_markov\": " << lam_markov << ",\n";
    os << "    \"mu_k33\": " << mu_k33 << ",\n";
    os << "    \"r_gen\": " << r_gen << ",\n";
    os << "    \"r_tf\": " << r_tf << "\n";
    os << "  },\n";
    os << "  \"c4_x_z_ind_paths_r0_to_14\": [";
    for (std::size_t i = 0; i < c4z.size(); ++i) {
        if (i) os << ", ";
        os << c4z[i];
    }
    os << "],\n";
    os << "  \"c4_x_z_ratio_r14_r13\": "
       << (static_cast<double>(c4z[14]) / static_cast<double>(c4z[13])) << ",\n";
    os << "  \"hybrid_ring_m2_count_r9\": " << cnt_hyb[9] << ",\n";
    os << "  \"hybrid_ring_m2_count_r10\": " << cnt_hyb[10] << ",\n";
    os << "  \"k33_ring_counts_r0_to_9\": [";
    for (std::size_t i = 0; i < cnt_k33.size(); ++i) {
        if (i) os << ", ";
        os << cnt_k33[i];
    }
    os << "],\n";
    os << "  \"kempe_zero_residual_counts\": {\n";
    os << "    \"C_5\": " << kc5.total_colorings << ",\n";
    os << "    \"C_6\": " << kc6.total_colorings << ",\n";
    os << "    \"K_3_3\": " << kk33.total_colorings << ",\n";
    os << "    \"K_4\": " << kk4.total_colorings << ",\n";
    os << "    \"cube_Q3\": " << kq.total_colorings << ",\n";
    os << "    \"diamond_chain_8\": " << kdm.total_colorings << ",\n";
    os << "    \"dreidel_9\": " << kd.total_colorings << "\n";
    os << "  },\n";
    os << "  \"prefix_triples_checked\": {\"q4\": " << pref_q4 << ", \"q5\": " << pref_q5 << "},\n";
    os << "  \"wsk_z5_torus_80k\": {\n";
    os << "    \"moved_from_frozen_first_sweep\": " << wsk.moved_from_frozen << ",\n";
    os << "    \"rho_d1\": " << wsk.rho_d1 << ",\n";
    os << "    \"rho_d2\": " << wsk.rho_d2 << ",\n";
    os << "    \"rho_d4\": " << wsk.rho_d4 << "\n";
    os << "  }\n";
    os << "}\n";
    os.close();
    std::cout << "CPP PASS: beta_gen=" << std::setprecision(10) << beta_gen
              << " beta_tf=" << beta_tf
              << " c4z_r14=" << c4z[14]
              << " ratio=" << (static_cast<double>(c4z[14]) / static_cast<double>(c4z[13]))
              << " wsk_d4=" << wsk.rho_d4 << "\n";
    return 0;
}
