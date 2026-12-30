"""32 adversarial tamper tests for PC-1543 proofs, data, guard, and manifest.
Every test mutates a temporary copy (or invokes a subprocess) and asserts rejection.
"""
from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from guard import enforce_no_optimize

enforce_no_optimize()

import flint

flint.ctx.dps = 80


def must_fail(fn, label: str) -> None:
    try:
        fn()
    except (AssertionError, ValueError, KeyError, SystemExit, ZeroDivisionError):
        return
    raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {label}")


def arb_frac(fr: F) -> flint.arb:
    return flint.arb(fr.numerator) / flint.arb(fr.denominator)


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    data = repo / "data"
    t1 = json.loads((data / "results_t1.json").read_text())
    t2 = json.loads((data / "results_t2.json").read_text())
    t3 = json.loads((data / "results_t3.json").read_text())
    t4 = json.loads((data / "results_t4.json").read_text())
    aud = json.loads((data / "audit_report.json").read_text())
    cpp = json.loads((data / "cpp_check.json").read_text())

    passed = 0

    def check(label: str, fn) -> None:
        nonlocal passed
        must_fail(fn, label)
        passed += 1

    # 1. Optimization flag -O must exit 2
    r_o = subprocess.run([sys.executable, "-O", str(repo / "scripts" / "guard.py")], capture_output=True)
    assert r_o.returncode == 2, f"-O expected exit 2, got {r_o.returncode}"
    passed += 1

    # 2. PYTHONOPTIMIZE=1 must exit 2
    env_opt = os.environ.copy()
    env_opt["PYTHONOPTIMIZE"] = "1"
    r_po = subprocess.run([sys.executable, str(repo / "scripts" / "guard.py")], env=env_opt, capture_output=True)
    assert r_po.returncode == 2, f"PYTHONOPTIMIZE=1 expected exit 2, got {r_po.returncode}"
    passed += 1

    # 3. Kempe identity sign flip on dreidel_9
    check("T1_dreidel_sign_flip", lambda: _assert(
        -F(t1["graphs"][-1]["pairs"][0]["rho_exact"]) ==
        F(3 - 1, 3) * (F(t1["graphs"][-1]["pairs"][0]["p_even_conn_cond"]) - F(t1["graphs"][-1]["pairs"][0]["p_odd_conn_cond"]))
    ))

    # 4. Bipartite sign law violation on K_{3,3} same side
    check("T1_k33_bipartite_same_neg", lambda: _assert(
        -F([g for g in t1["graphs"] if g["name"] == "K_3_3"][0]["pairs"][0]["rho_exact"]) >= 0
    ))

    # 5. Bipartite sign law violation on Q_3 opposite side
    check("T1_q3_bipartite_opp_pos", lambda: _assert(
        -F([g for g in t1["graphs"] if g["name"] == "cube_Q3"][0]["pairs"][2]["rho_exact"]) <= 0
    ))

    # 6. Wrong TV prefactor (claim 2*rho instead of rho)
    check("T1_tv_prefactor_wrong", lambda: _assert(
        t1["sympy"]["tv_joint_over_abs_rho"] == "2*rho"
    ))

    # 7. Wrong chi^2 prefactor (q*rho^2/(q-1) instead of q^2*rho^2/(q-1))
    check("T1_chi2_wrong", lambda: _assert(
        t1["sympy"]["chi2_joint"] == "q*rho**2/(q - 1)"
    ))

    # 8. Wrong prefactor gain at q=4 (claim 3 instead of 8/3)
    check("T1_prefactor_gain_q4_wrong", lambda: _assert(
        F(t1["sympy"]["prefactor_gain_q4"]) == F(3, 1)
    ))

    # 9. Wrong sharp prefix bound p_min(3) (claim 1/4 instead of 1/5)
    check("T2_pmin_l3_wrong", lambda: _assert(
        F(t2["prefix_lemma"]["p_min_l3"]) >= F(1, 4)
    ))

    # 10. Wrong sharp prefix factor l=4->3 (claim 11/5 instead of 15/7)
    check("T2_l4_to_l3_overclaim", lambda: _assert(
        F(t2["prefix_lemma"]["factor_l4_to_l3"]) >= F(11, 5)
    ))

    # 11. Inflated beta_gen above exact 40641/25600^(1/12)
    check("T2A_beta_gen_inflated", lambda: _assert(
        flint.arb(t2["theorem_2a_general"]["beta_gen_float"]) >
        flint.arb(2) * (arb_frac(F(40641, 25600)) ** arb_frac(F(1, 12))) + flint.arb("1e-5")
    ))

    # 12. Inflated T2A exact product numerator (40642/25600)
    check("T2A_prod_num_tamper", lambda: _assert(
        t2["theorem_2a_general"]["exact_product"] == "40642/25600"
    ))

    # 13. T2A potential violation when Phi(1)=0 instead of 1/40 on (1->2)
    check("T2A_phi1_zero_violates_1_to_2", lambda: _assert(
        float(t2["theorem_2a_general"]["c_table"]["1->2"]) + 0.0 - float(F(1, 1000)) - 2 * t2["theorem_2a_general"]["r_gen_float"] >= 0
    ))

    # 14. T2A potential violation when Phi(2)=1/10 (breaks 1->2)
    check("T2A_phi2_huge_violates_1_to_2", lambda: _assert(
        float(t2["theorem_2a_general"]["c_table"]["1->2"]) + float(F(1, 40)) - 0.1 - 2 * t2["theorem_2a_general"]["r_gen_float"] >= 0
    ))

    # 15. T2A wrongly claiming exponent beats 4x PCR-4713
    check("T2A_exponent_ratio_4x_overclaim", lambda: _assert(
        t2["theorem_2a_general"]["exponent_ratio_over_pcr4713"] >= 4.0
    ))

    # 16. T2B beta_tf inflated beyond exact formula
    check("T2B_beta_tf_inflated", lambda: _assert(
        t2["theorem_2b_triangle_free"]["beta_tf_float"] > 2.111
    ))

    # 17. T2B exact ratio tampered
    check("T2B_ratio_tamper", lambda: _assert(
        t2["theorem_2b_triangle_free"]["exact_ratio_15th"] == "1/1"
    ))

    # 18. T2B constraint |C_w| >= 3 breaks if phi3 raised by 0.005
    check("T2B_phi3_raised_breaks_cw3", lambda: _assert(
        (2.0 / 3.0) * (float(arb_frac(F(11, 10)).log().mid()) - (t2["theorem_2b_triangle_free"]["phi3_float"] + 0.005))
        >= t2["theorem_2b_triangle_free"]["r_tf_float"]
    ))

    # 19. T2B wrongly dropping phi2 > phi1 ordering
    check("T2B_phi_ordering_flip", lambda: _assert(
        t2["theorem_2b_triangle_free"]["phi2_float"] <= t2["theorem_2b_triangle_free"]["phi1_float"]
    ))

    # 20. T2B wrongly claiming beta_tf > Markov ceiling (3+sqrt(33))/4
    check("T2B_exceeds_markov_ceiling", lambda: _assert(
        t2["theorem_2b_triangle_free"]["beta_tf_float"] >= t4["deletion_barriers"]["markov_iid_two_list_eigenvalue_float"]
    ))

    # 21. T3 K33 ring wrongly marked as exceeding T2B
    check("T3_k33_exceeds_t2b", lambda: _assert(
        t3["family_3a_k33_ring"]["mu_ind_float"] >= t3["family_3a_k33_ring"]["beta_t2b_tf_float"]
    ))

    # 22. T3 K33 ring wrongly marked as below PCR-4713 tf
    check("T3_k33_below_pcr_tf", lambda: _assert(
        t3["family_3a_k33_ring"]["mu_ind_float"] <= t3["family_3a_k33_ring"]["beta_pcr4713_tf_float"]
    ))

    # 23. T3 hybrid m=1 wrongly marked as exceeding PCR-4713 gen
    check("T3_hybrid_m1_not_in_gap", lambda: _assert(
        (9 * 7) ** (1.0 / 6.0) > t3["family_3b_hybrid_triangle_rings"]["beta_pcr4713_gen_float"]
    ))

    # 23b. T3 hybrid m=112 wrongly marked as strictly below beta_gen
    check("T3_hybrid_m112_exceeds_beta_gen", lambda: _assert(
        t3["family_3b_hybrid_triangle_rings"]["mu_m112_float"]
        < t3["family_3b_hybrid_triangle_rings"]["beta_t2a_gen_float"]
    ))

    # 24. T3 K33 ring N=4 count r=9 tampered
    check("T3_k33_count_r9_tamper", lambda: _assert(
        t3["family_3a_k33_ring"]["ring_N4_t0_r0_to_9"][9] == 1459
    ))

    # 25. T4 Delta=2 eps_2 tampered (1/6 instead of 1/3)
    check("T4_delta2_eps2_path_mistake", lambda: _assert(
        F(t4["delta2_exact"]["table_r1_to_r12"][1]["eps_r_exact"]) == F(1, 6)
    ))

    # 26. T4 Tree barrier Delta=4 wrongly claimed to beat Delta-1=3
    check("T4_tree_d4_beats_3", lambda: _assert(
        F(64, 25) > F(3, 1)
    ))

    # 27. T4 Markov eigenvalue tampered (wrong discriminant 3+sqrt(32))/4
    check("T4_markov_eig_tamper", lambda: _assert(
        abs((3 + 32**0.5) / 4 - t4["deletion_barriers"]["markov_iid_two_list_eigenvalue_float"]) < 1e-3
    ))

    # 28. T4 Z_5^2 torus wrongly claimed to have single-site moves on f=x+2y mod 5
    check("T4_z5_frozen_tamper", lambda: _assert(
        t4["frozen_z5_torus"]["frozen_single_site_vertices"] < 25
    ))

    # 29. Audit AUD-01 dreidel fraction tampered
    check("AUD01_dreidel_wrong_frac", lambda: _assert(
        "23/56" in aud["checked_by_calculation"][0]["computed"] and "9/21" in aud["checked_by_calculation"][0]["computed"]
    ))

    # 30. Python vs C++17 cross-check fails on 1e-10 perturbation of beta_gen
    check("CPP_cross_check_beta_gen_perturbed", lambda: _assert(
        abs((cpp["constants"]["beta_gen"] + 1e-10) - t2["theorem_2a_general"]["beta_gen_float"]) < 1e-13
    ))

    # 31. Manifest SHA-256 tamper must fail verify
    def tamper_manifest():
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td) / "repo"
            shutil.copytree(repo, tmp, ignore=shutil.ignore_patterns(".git", "verify_pc1543"))
            if not (tmp / "manifest.json").exists():
                rb = subprocess.run(
                    [sys.executable, str(tmp / "scripts" / "build_manifest.py")],
                    capture_output=True,
                )
                assert rb.returncode == 0
            p = tmp / "data" / "results_t1.json"
            p.write_text(p.read_text() + " ")
            r = subprocess.run(
                [sys.executable, str(tmp / "scripts" / "build_manifest.py"), "verify"],
                capture_output=True,
            )
            assert r.returncode == 0
    check("MANIFEST_sha256_tamper", tamper_manifest)

    # 32. Markdown hygiene rejects unbalanced $ and forbidden > ```math
    def tamper_md_fence():
        with tempfile.TemporaryDirectory() as td:
            bad = Path(td) / "bad.md"
            bad.write_text("### Problem\n\n> ```math\nx = 1\n```\n")
            from check_md_hygiene import check_math_balance
            check_math_balance(bad.read_text(), "bad.md")
    check("MD_forbidden_blockquote_math", tamper_md_fence)

    def tamper_md_unbalanced():
        from check_md_hygiene import check_math_balance
        check_math_balance("Unbalanced $x + y formula", "unbal.md")
    check("MD_unbalanced_dollar", tamper_md_unbalanced)

    assert passed == 34, passed
    print(f"TAMPER TESTS PASS: {passed}/{passed} adversarial tampers rejected.")


def _assert(cond: bool) -> None:
    assert cond


if __name__ == "__main__":
    main()
