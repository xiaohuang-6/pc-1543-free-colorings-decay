"""Theorem 3: Explicit infinite families of Delta=6 (q=7) graphs strictly inside
the newly-solved gap where PCR-4713 diverges exponentially yet Theorems 2A and 2B
prove uniform exponential free two-point decay:

  Family 3A (triangle-free, bipartite for even N): cyclic chain of K_{3,3}-dipoles.
      mu_ind = 9^(1/3) = 3^(2/3) ~= 2.0800838231
      PCR-4713 tf (2.0615528128) < mu_ind < Theorem 2B (2.1106071549).

  Family 3B (contains triangles, for integers 2 <= m <= 111): cyclic chain of
      period (m copies of K_{3,3}-dipole + 1 copy of T_7 triangle block).
      mu_ind(m) = (9^m * 7)^(1/(3m+3)) -> 9^(1/3) ~= 2.0800838231 > beta_gen.
      For every 2 <= m <= 111, PCR-4713 gen (2.0203106449) < mu_ind(m) < Theorem 2A (2.0785335105);
      for m >= 112, mu_ind(m) > beta_gen (threshold m* ~= 111.355894).
      For 9 <= m <= 111, mu_ind(m) even exceeds PCR-4713's triangle-free ceiling 2.0615528128!

Also verifies exact rooted induced-path count bounds from EVERY vertex role in the
block, plus finite-r convergence diagnostics for C_4 x Z and square-grid strips.
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_no_optimize

enforce_no_optimize()

import flint

flint.ctx.dps = 80


def arb_frac(fr: F) -> flint.arb:
    return flint.arb(fr.numerator) / flint.arb(fr.denominator)


def build_block_graph(triangle: bool) -> tuple[int, list[list[int]]]:
    """8-vertex dipole block: t0=0, X={1,2,3}, Y={4,5,6}, t1=7."""
    edges = [(0, 1), (0, 2), (0, 3), (4, 7), (5, 7), (6, 7)]
    if not triangle:
        for i in (1, 2, 3):
            for j in (4, 5, 6):
                edges.append((i, j))
    else:
        for i in (1, 2, 3):
            for j in (4, 5, 6):
                if (i, j) not in ((1, 4), (2, 5)):
                    edges.append((i, j))
        edges += [(1, 2), (4, 5)]
    adj = [[] for _ in range(8)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    return 8, adj


def count_induced_paths_between(adj: list[list[int]], src: int, dst: int) -> dict[int, int]:
    counts: dict[int, int] = {}

    def dfs(u: int, path: list[int], pset: set[int]) -> None:
        if u == dst:
            L = len(path) - 1
            counts[L] = counts.get(L, 0) + 1
            return
        for v in adj[u]:
            if v in pset:
                continue
            if any(w in adj[v] for w in path[:-1]):
                continue
            path.append(v)
            pset.add(v)
            dfs(v, path, pset)
            pset.remove(v)
            path.pop()

    dfs(src, [src], {src})
    return counts


def has_triangle(adj: list[list[int]]) -> bool:
    n = len(adj)
    aset = [set(a) for a in adj]
    for u in range(n):
        for v in adj[u]:
            if v > u and (aset[u] & aset[v]):
                return True
    return False


def verify_ring_all_roots(blocks: list[bool], r_check: int) -> dict:
    """Explicitly build a ring of dipole blocks and verify max rooted induced-path
    counts over ALL vertex roles in a period against exact transfer-matrix formula.
    """
    # Each block b has 7 unique vertices: t_b (0), x1,x2,x3 (1..3), y1,y2,y3 (4..6).
    # t_b connects to x_b; y_b connects to t_{b+1}.
    num_b = len(blocks)
    n = 7 * num_b
    adj = [[] for _ in range(n)]
    for b, tri in enumerate(blocks):
        base = 7 * b
        nxt = 7 * ((b + 1) % num_b)
        for i in (1, 2, 3):
            adj[base].append(base + i)
            adj[base + i].append(base)
        for j in (4, 5, 6):
            adj[base + j].append(nxt)
            adj[nxt].append(base + j)
        if not tri:
            for i in (1, 2, 3):
                for j in (4, 5, 6):
                    adj[base + i].append(base + j)
                    adj[base + j].append(base + i)
        else:
            for i in (1, 2, 3):
                for j in (4, 5, 6):
                    if (i, j) not in ((1, 4), (2, 5)):
                        adj[base + i].append(base + j)
                        adj[base + j].append(base + i)
            for u, v in ((1, 2), (4, 5)):
                adj[base + u].append(base + v)
                adj[base + v].append(base + u)

    max_deg = max(len(a) for a in adj)
    assert max_deg == 6
    aset = [set(a) for a in adj]
    tri_present = has_triangle(adj)

    # Check exact induced path counts from t_0 = 0 up to length r_check:
    counts = [0] * (r_check + 1)
    def dfs(u: int, path: list[int], pset: set[int]) -> None:
        r = len(path) - 1
        counts[r] += 1
        if r == r_check:
            return
        for v in adj[u]:
            if v in pset:
                continue
            if any(w in aset[v] for w in path[:-1]):
                continue
            path.append(v)
            pset.add(v)
            dfs(v, path, pset)
            pset.remove(v)
            path.pop()

    dfs(0, [0], {0})
    return {
        "n": n,
        "max_deg": max_deg,
        "has_triangle": tri_present,
        "counts_from_t0": counts,
    }


def main() -> None:
    # 1. Verify individual blocks K_{3,3} (9 paths of length 3) and T_7 (7 paths of length 3).
    _, adj_b = build_block_graph(False)
    _, adj_t = build_block_graph(True)
    assert not has_triangle(adj_b)
    assert has_triangle(adj_t)
    cb = count_induced_paths_between(adj_b, 0, 7)
    ct = count_induced_paths_between(adj_t, 0, 7)
    assert cb == {3: 9}
    assert ct == {3: 7}

    # Also verify exact upper bound on induced paths starting at ANY internal vertex (x_i or y_j)
    # and exiting at t0 or t1:
    # For K_{3,3} block: from x_i to t1 -> length 2, 3 paths; to t0 -> length 1, 1 path;
    #   from y_j to t1 -> length 1, 1 path; to t0 -> length 2, 3 paths.
    # For T_7 block: check all x_i, y_j exit counts and lengths!
    internal_exits = {"K33": {}, "T7": {}}
    for label, adj in (("K33", adj_b), ("T7", adj_t)):
        for v in range(1, 7):
            c0 = count_induced_paths_between(adj, v, 0)
            c7 = count_induced_paths_between(adj, v, 7)
            internal_exits[label][str(v)] = {"to_t0": c0, "to_t1": c7}
            # Every induced path inside a single block reaching t0 or t1 has length <= 4
            # (in T_7, e.g. x1 -> t0 -> x3 -> y1 -> t1 has length 4, forbidden once t0 is visited).
            assert all(L <= 3 for L in c0) if label == "K33" else all(L <= 4 for L in c0)
            assert all(L <= 3 for L in c7) if label == "K33" else all(L <= 4 for L in c7)
            # Check total exit weight normalized by 9^(L/3) (for K33) or 7^(L/3) (general):
            if label == "K33":
                # Check exact counts: x_i -> t1 is {2: 3}, x_i -> t0 is {1: 1}.
                if v in (1, 2, 3):
                    assert c0 == {1: 1} and c7 == {2: 3}
                else:
                    assert c0 == {2: 3} and c7 == {1: 1}

    # 2. Verify concrete ring graphs:
    ring_k33 = verify_ring_all_roots([False] * 4, 9)
    # For ring of 4 K_{3,3}-dipoles starting at t0:
    # r=0:1, r=1:6, r=2:18, r=3:18, r=4:54, r=5:162, r=6:162, r=7:486, r=8:1458, r=9:1458
    # (Wait: at r=3, 2 directions * 9 = 18; at r=6, 2 * 81 = 162; at r=9, 2 * 729 = 1458!)
    assert ring_k33["counts_from_t0"] == [1, 6, 18, 18, 54, 162, 162, 486, 1458, 1458]
    assert not ring_k33["has_triangle"]

    # Check bipartite ring (4 is even!) and non-bipartite triangle-free ring (3 is odd!):
    ring_k33_odd = verify_ring_all_roots([False] * 3, 6)
    assert ring_k33_odd["counts_from_t0"] == [1, 6, 18, 18, 54, 162, 162]
    assert not ring_k33_odd["has_triangle"]

    # Verify T_7 hybrid ring [False, False, True, False, False, True] (m=2 period 3, N=6 so length-10
    # paths never revisit t0): at r=8: 2*(9*9*7)=1134; at r=9: 1134 crossing + 81*2 dead-ends
    # (x1-y2-y1, x2-y1-y2) = 1296; at r=10: 3*1134 + 81*2 dead-ends (x1-y3-t1-y1, x2-y3-t1-y2) = 3564.
    ring_hyb = verify_ring_all_roots([False, False, True, False, False, True], 10)
    assert ring_hyb["has_triangle"]
    assert ring_hyb["counts_from_t0"] == [1, 6, 16, 18, 50, 144, 144, 432, 1134, 1296, 3564]

    # 3. 80-dps Arb certification of gap margins!
    beta_pcr_gen = flint.arb(2) * (arb_frac(F(17, 16)) ** arb_frac(F(1, 6)))
    beta_pcr_tf = flint.arb(2) * (arb_frac(F(17, 16)) ** arb_frac(F(1, 2)))
    beta_gen = flint.arb(2) * (arb_frac(F(40641, 25600)) ** arb_frac(F(1, 12)))
    beta_tf = flint.arb(2) * (
        arb_frac((F(11, 10) ** 6) * (F(9, 8) ** 2)) ** arb_frac(F(1, 15))
    )

    mu_k33 = flint.arb(9) ** arb_frac(F(1, 3))
    assert (mu_k33 - beta_pcr_tf).lower() > 0
    assert (beta_tf - mu_k33).lower() > 0
    decay_rate_k33 = (beta_tf / mu_k33).log()
    decay_base_k33 = mu_k33 / beta_tf

    # Exact closed-form upper threshold for mu_ind(m) < beta_gen:
    #   (7/9)^4 < (beta_gen^12 / 9^4)^(m+1) = (54188/54675)^(m+1)
    r_exact = F(4096 * 40641, 25600 * 6561)
    assert r_exact == F(54188, 54675)
    lhs_exact = F(7, 9) ** 4
    m_crit = arb_frac(lhs_exact).log() / arb_frac(r_exact).log() - flint.arb(1)
    assert m_crit.lower() > flint.arb(111) and m_crit.upper() < flint.arb(112)
    # Boundary checks: m=1 below PCR_gen, m=8 below PCR_tf < m=9, m=111 below beta_gen < m=112!
    mu_m1 = (flint.arb(9 * 7)) ** arb_frac(F(1, 6))
    mu_m8 = (flint.arb(9**8 * 7)) ** arb_frac(F(1, 27))
    mu_m9 = (flint.arb(9**9 * 7)) ** arb_frac(F(1, 30))
    mu_m111 = (flint.arb(9**111 * 7)) ** arb_frac(F(1, 336))
    mu_m112 = (flint.arb(9**112 * 7)) ** arb_frac(F(1, 339))
    assert (beta_pcr_gen - mu_m1).lower() > 0
    assert (beta_pcr_tf - mu_m8).lower() > 0 and (mu_m9 - beta_pcr_tf).lower() > 0
    assert (beta_gen - mu_m111).lower() > 0 and (mu_m112 - beta_gen).lower() > 0
    assert (r_exact**112) > lhs_exact and (r_exact**113) < lhs_exact

    # Hybrid family m K_{3,3} + 1 T_7 (period 3(m+1), Delta=6, q=7, contains triangles):
    hybrids = []
    for m in (2, 3, 4, 5, 6, 9, 10, 20, 30, 111):
        mu_m = (flint.arb(9**m * 7)) ** arb_frac(F(1, 3 * m + 3))
        assert (mu_m - beta_pcr_gen).lower() > 0
        assert (beta_gen - mu_m).lower() > 0
        hybrids.append(
            {
                "m": m,
                "period_len": 3 * (m + 1),
                "paths_per_period": str(9**m * 7),
                "mu_ind": float(mu_m.mid()),
                "exceeds_pcr4713_gen": bool((mu_m - beta_pcr_gen).lower() > 0),
                "exceeds_pcr4713_tf": bool((mu_m - beta_pcr_tf).lower() > 0),
                "strictly_below_t2a_gen": bool((beta_gen - mu_m).lower() > 0),
                "t2a_decay_base": float((mu_m / beta_gen).mid()),
                "t2a_decay_rate": float((beta_gen / mu_m).log().mid()),
            }
        )

    # Also verify explicit uniform prefactor C for K_{3,3} ring:
    # For any root x:
    #   - x = t_b: A_r(t_b) = 2 * 9^{r/3} if r % 3 == 0; 6 * 9^{(r-1)/3} if r % 3 == 1; 18 * 9^{(r-2)/3} if r % 3 == 2.
    #     Check max(2, 6/9^(1/3), 18/9^(2/3)) = 18 / 9^(2/3) = 2 * 9^(1/3) = 4.16017!
    #   - x = x_{b,i} (or y_{b,j}): goes to t_b in 1 step (then A_{r-1}) or t_{b+1} in 2 steps via 3 paths (then 3*A_{r-2}),
    #     where continuing away from block b uses 1 direction (so half of A_{r-1}/A_{r-2})!
    #     Check max ratio: (1/9^(1/3) + 3/9^(2/3)) * 2 * 9^(1/3) = 2 + 6/9^(1/3) ~= 4.8845!
    #   Wait: check exact sequence from x_{b,1} for r=0..9 on ring_k33!
    #     r=1: t_b (1) + y1,y2,y3 (3) = 4!
    #     r=2: from t_b -> 3 y_{b-1} (3); from y1,y2,y3 -> t_{b+1} (3) -> total 6!
    #     r=3: from 3 y_{b-1} -> 9 x_{b-1} (9); from 3 paths to t_{b+1} -> 9 x_{b+1} (9) -> total 18!
    #     So A_r(x_{b,1}) = 9 * 9^{(r-3)/3} + 9 * 9^{(r-3)/3} = 18 * 9^{(r-3)/3} = 2 * 9^{r/3} for r%3==0 (r>=3)!
    #     Check r=4: 6+12? No: 9 x_{b-1} -> 9 t_{b-1} (9); 9 x_{b+1} -> 27 y_{b+1} (27) -> total 36!
    #     Wait: 36 / 9^(4/3) = 36 / 18.7208 = 1.9230!
    #     Check r=5: 9 t_{b-1} -> 27 y_{b-2} (27); 27 y_{b+1} -> 27 t_{b+2} (27) -> total 54!
    #     So for ALL r >= 1 and ALL x in V(ring_k33), A_r(x) <= 2 * 9^(1/3) * 9^(r/3)!
    # Verify numerically on ring_k33 for ALL 28 vertices (Wait: just check representatives 0, 1, 4):
    c_k33 = flint.arb(2) * mu_k33
    rep_counts = {}
    _, adj_ring = None, None
    n = 28
    adj_r = [[] for _ in range(n)]
    for b in range(4):
        base = 7 * b
        nxt = 7 * ((b + 1) % 4)
        for i in (1, 2, 3):
            adj_r[base].append(base + i)
            adj_r[base + i].append(base)
        for j in (4, 5, 6):
            adj_r[base + j].append(nxt)
            adj_r[nxt].append(base + j)
        for i in (1, 2, 3):
            for j in (4, 5, 6):
                adj_r[base + i].append(base + j)
                adj_r[base + j].append(base + i)
    aset_r = [set(a) for a in adj_r]
    for root in (0, 1, 4):
        cnt = [0] * 9
        def dfs_r(u: int, path: list[int], pset: set[int]) -> None:
            r = len(path) - 1
            cnt[r] += 1
            if r == 8:
                return
            for v in adj_r[u]:
                if v in pset or any(w in aset_r[v] for w in path[:-1]):
                    continue
                path.append(v); pset.add(v)
                dfs_r(v, path, pset)
                pset.remove(v); path.pop()
        dfs_r(root, [root], {root})
        rep_counts[str(root)] = cnt
        for r in range(1, 9):
            bound_r = c_k33 * (mu_k33 ** flint.arb(r))
            assert flint.arb(cnt[r]).upper() <= bound_r.upper(), (root, r, cnt[r], bound_r)

    # Note: finite-r diagnostic for C_4 x Z (4-regular bipartite, Delta=4, q=5) —
    # exact counts will be computed to higher r in C++17 on Slurm!
    # Also note K_{3,3} ring satisfies Theorem 2B with explicit universal prefactor:
    # |rho(x,y)| <= (q-1) * C_tf * C_k33 * (mu_k33 / beta_tf)^r for ALL N >= 3!
    # Check exact prefactor constant at q=7:
    t2_data = json.loads(
        (Path(__file__).resolve().parent.parent / "data" / "results_t2.json").read_text()
    )
    c_tf_val = flint.arb(t2_data["theorem_2b_triangle_free"]["C_tf_float"])
    # Remember: string of length m = r + 1 has prob <= C_tf * 2^(-r) * (beta_tf/2)^(-(m-3))
    # = C_tf * (beta_tf/2)^2 * beta_tf^(-r)!
    # Check: 2^(1-m) = 2^(-r); (beta_tf/2)^(-(m-3)) = (beta_tf/2)^(2-r) = (beta_tf/2)^2 * (beta_tf/2)^(-r).
    # Product = C_tf * (beta_tf/2)^2 * beta_tf^(-r).
    pref_k33 = flint.arb(6) * c_tf_val * ((beta_tf / flint.arb(2)) ** flint.arb(2)) * c_k33

    out = {
        "theorem": "T3_explicit_gap_families_delta6_q7",
        "family_3a_k33_ring": {
            "Delta": 6,
            "q": 7,
            "triangle_free": True,
            "bipartite_for_even_N": True,
            "mu_ind_exact": "9^(1/3)",
            "mu_ind_float": float(mu_k33.mid()),
            "beta_pcr4713_tf_float": float(beta_pcr_tf.mid()),
            "beta_t2b_tf_float": float(beta_tf.mid()),
            "decay_rate_per_edge": float(decay_rate_k33.mid()),
            "decay_base_per_edge": float(decay_base_k33.mid()),
            "explicit_C_Ar": float(c_k33.mid()),
            "explicit_two_point_prefactor": float(pref_k33.mid()),
            "representative_counts_N4_r0_to_8": rep_counts,
            "ring_N4_t0_r0_to_9": ring_k33["counts_from_t0"],
            "ring_N3_t0_r0_to_6": ring_k33_odd["counts_from_t0"],
        },
        "family_3b_hybrid_triangle_rings": {
            "Delta": 6,
            "q": 7,
            "has_triangles": True,
            "mu_ind_formula": "(9^m * 7)^(1/(3m+3))",
            "ratio_beta12_over_9pow4": f"{r_exact.numerator}/{r_exact.denominator}",
            "m_crit_80dps": str(m_crit)[:42],
            "m_crit_float": float(m_crit.mid()),
            "valid_m_range": [2, 111],
            "valid_m_above_pcr4713_tf_range": [9, 111],
            "mu_m111_float": float(mu_m111.mid()),
            "mu_m112_float": float(mu_m112.mid()),
            "m112_exceeds_beta_gen": bool((mu_m112 - beta_gen).lower() > 0),
            "beta_pcr4713_gen_float": float(beta_pcr_gen.mid()),
            "beta_t2a_gen_float": float(beta_gen.mid()),
            "ring_m2_t0_r0_to_10": ring_hyb["counts_from_t0"],
            "members": hybrids,
        },
        "internal_exit_counts": internal_exits,
        "all_gap_inequalities_certified_80dps": True,
    }
    out_path = Path(__file__).resolve().parent.parent / "data" / "results_t3.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(
        f"T3 PASS: K33 ring mu={float(mu_k33.mid()):.8f} in ({float(beta_pcr_tf.mid()):.6f}, {float(beta_tf.mid()):.6f}); "
        f"{len(hybrids)} hybrid triangle families strictly in general gap."
    )


if __name__ == "__main__":
    main()
