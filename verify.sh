#!/usr/bin/env bash
set -euo pipefail

# Refuse Python optimization flags (-O/-OO/PYTHONOPTIMIZE) with literal exit 2.
if [ -n "${PYTHONOPTIMIZE:-}" ]; then
  echo "ERROR: PYTHONOPTIMIZE is set; refusing to run without active assertions." >&2
  exit 2
fi
for arg in "$@"; do
  case "$arg" in
    -O|-OO)
      echo "ERROR: Optimization flag $arg is forbidden." >&2
      exit 2
      ;;
  esac
done

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_ROOT"

# Verify guard actively rejects -O and PYTHONOPTIMIZE=1
set +e
python3 -O scripts/guard.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 scripts/guard.py >/dev/null 2>&1
RC_PO=$?
set -e
test "$RC_O" -eq 2
test "$RC_PO" -eq 2

# 1. Run Theorem 1-4 proofs & dynamic literature audit
python3 scripts/prove_theorem_1.py
python3 scripts/prove_theorem_2.py
python3 scripts/prove_theorem_3.py
python3 scripts/prove_theorem_4.py
python3 scripts/audit_literature.py

# 2. Compile & run zero-warning ISO C++17 verifier
CPP_BIN="$(mktemp /tmp/verify_pc1543.XXXXXX)"
trap 'rm -f "$CPP_BIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/verify_pc1543.cpp -o "$CPP_BIN"
"$CPP_BIN" data/cpp_check.json

# 3. Cross-check Python (80-dps Arb) vs ISO C++17 (long double) to < 1e-13
python3 - <<'EOF'
import json, sys
sys.path.insert(0, "scripts")
from guard import enforce_no_optimize
enforce_no_optimize()

t2 = json.load(open("data/results_t2.json"))
t3 = json.load(open("data/results_t3.json"))
t4 = json.load(open("data/results_t4.json"))
cpp = json.load(open("data/cpp_check.json"))

checks = [
    ("beta_gen", cpp["constants"]["beta_gen"], t2["theorem_2a_general"]["beta_gen_float"]),
    ("beta_tf", cpp["constants"]["beta_tf"], t2["theorem_2b_triangle_free"]["beta_tf_float"]),
    ("r_gen", cpp["constants"]["r_gen"], t2["theorem_2a_general"]["r_gen_float"]),
    ("r_tf", cpp["constants"]["r_tf"], t2["theorem_2b_triangle_free"]["r_tf_float"]),
    ("beta_pcr_gen", cpp["constants"]["beta_pcr_gen"], t2["theorem_2a_general"]["beta_pcr4713_gen_float"]),
    ("beta_pcr_tf", cpp["constants"]["beta_pcr_tf"], t2["theorem_2b_triangle_free"]["beta_pcr4713_tf_float"]),
    ("mu_k33", cpp["constants"]["mu_k33"], t3["family_3a_k33_ring"]["mu_ind_float"]),
    ("lam_markov", cpp["constants"]["lam_markov"], t4["deletion_barriers"]["markov_iid_two_list_eigenvalue_float"]),
]
max_err = 0.0
for name, c_val, p_val in checks:
    err = abs(c_val - p_val)
    max_err = max(max_err, err)
    assert err < 1e-13, (name, c_val, p_val, err)

assert cpp["k33_ring_counts_r0_to_9"] == t3["family_3a_k33_ring"]["ring_N4_t0_r0_to_9"]
assert cpp["hybrid_ring_m2_count_r9"] == t3["family_3b_hybrid_triangle_rings"]["ring_m2_t0_r0_to_10"][9]
assert cpp["hybrid_ring_m2_count_r10"] == t3["family_3b_hybrid_triangle_rings"]["ring_m2_t0_r0_to_10"][10]
assert cpp["kempe_zero_residual_counts"]["dreidel_9"] == 336
print(f"CROSS-CHECK PASS: max_err={max_err:.3e} (< 1e-13)")
EOF

# 4. Run 34 adversarial tamper tests
python3 scripts/tamper_tests.py

# 5. Check markdown hygiene & leak scan
python3 scripts/check_md_hygiene.py

# 6. Check PYC_COUNT=0 inside repository
PYC_COUNT="$(find "$REPO_ROOT" \( -name '*.pyc' -o -name '__pycache__' \) | wc -l)"
test "$PYC_COUNT" -eq 0
echo "PYC_COUNT=$PYC_COUNT"

# 7. Verify SHA-256 manifest if present (or note build step)
if [ "${SKIP_MANIFEST:-0}" != "1" ] && [ -f manifest.json ]; then
  python3 scripts/build_manifest.py verify
fi

echo "VERIFY_SH=PASS"
