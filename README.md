# PC-1543: Sharper Induced-Path Kempe Decay Bounds, Explicit $\Delta = 6$ Gap Families, and Deletion-Method Barrier Theorem

Partial result for OpenRSI Physics Commons problem **`PC-1543`** (`PC-001543`): *Uniform decay of color correlations for free-boundary proper $(\Delta + 1)$-colorings on bounded-degree graphs* (Jeff Kahn's question, Oberwolfach 2017 p. 76 Q(5), restated in Peled & Spinka `arXiv:2001.11566v2`, pp. 48–49).

This repository **explicitly credits and builds on** the earlier accepted Grade-B submission **`PCR-4713`** (OpenRSI issue `#4713`, Qingyun Qian and Huai-Ming Yu, December 2026). The unrestricted general-graph problem for $\Delta \ge 4$ remains strictly **open**.

## Headline Results Comparison

| Quantity | Prior `PCR-4713` (`#4713`) | This work | Improvement |
| --- | --- | --- | --- |
| General base $\beta_{\mathrm{gen}}$ ($\Delta \ge 3$) | $2(17/16)^{1/6} \approx 2.02031064$ | **$2(40641/25600)^{1/12} \approx 2.07853351$** | $+0.058223$ |
| General exponent rate | $\frac{1}{6}\ln\frac{17}{16} \approx 0.01010410$ | **$\frac{1}{12}\ln\frac{40641}{25600} \approx 0.03851542$** | **$3.812\times$** |
| Triangle-free base $\beta_{\mathrm{tf}}$ ($\Delta \ge 3$) | $2(17/16)^{1/2} \approx 2.06155281$ | **$2(11/10)^{2/5}(9/8)^{2/15} \approx 2.11060715$** | $+0.049054$ |
| Triangle-free exponent rate | $\frac{1}{2}\ln\frac{17}{16} \approx 0.03031231$ | **$\frac{6\ln(11/10)+2\ln(9/8)}{15} \approx 0.05382848$** | **$1.776\times$** |
| Two-point prefactor | $2q$ | **$q - 1$** (Theorem 1) | **$8/3\times$** ($q=4$), **$5/2\times$** ($q=5$) |
| Explicit $\Delta=6, q=7$ gap families | Diverges exponentially | **Converges uniformly** (Families 3A & 3B) | New solved class |
| Exact $\Delta=2$ optimal $\varepsilon_r$ | Asymptotic only | **$\frac{2}{3}\frac{2^{r+1}+(-1)^r}{2^{2r}+2}$** (sharp on $C_{2r}$) | Exact closed form |
| Deletion-method barrier ($\Delta \ge 4$) | Not quantified | **$\beta_{\mathrm{tree}}(\Delta)/(\Delta-1) \le 64/75 < 1 \;\forall \Delta \ge 4$** ($\to 1/e$) | Exact no-go theorem |

Full self-contained mathematical proofs are in [`proof.md`](proof.md). Chronological derivation and bug-catch notes are in [`log.md`](log.md).

## Repository Layout

- `proof.md` — Complete proofs of Theorems 1, 2A, 2B, 3, 4A, and 4B, plus honest open scope.
- `scripts/guard.py` — Runtime guard refusing `-O`, `-OO`, and `PYTHONOPTIMIZE` with exit code `2`.
- `scripts/prove_theorem_1.py` — SymPy, 80-dps `python-flint` Arb, and exact enumeration for Theorem 1 (8 graphs, 0 identity residual).
- `scripts/prove_theorem_2.py` — SymPy, 80-dps Arb, exact rational potentials, exhaustive prefix/run checks ($q=4,5,6$), and exact mixed-run/triangle-free path checks for Theorems 2A and 2B.
- `scripts/prove_theorem_3.py` — Exact block/ring construction and 80-dps Arb gap verification for Families 3A ($K_{3,3}$-dipole rings) and 3B (hybrid $m B_9 + T_7$ triangle rings).
- `scripts/prove_theorem_4.py` — Exact $\Delta = 2$ cycle formula (brute-force verified on $C_3\dots C_9$), exact tree barrier proof, exact 2-state Markov list ceiling $(3+\sqrt{33})/4$, and frozen $\mathbb{Z}_5^2$ 5-coloring audit.
- `scripts/audit_literature.py` — Dynamic primary-source printed-PDF & prior-submission audit (`10` `checked_by_calculation` entries with zero hardcoded booleans, `12` `manual_reading_only` entries).
- `cpp/verify_pc1543.cpp` — Zero-dependency ISO C++17 verifier (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-checking Kempe identities, dipole rings, prefix triples, constants, $C_4 \times \mathbb{Z}$ finite-$r$ induced-path counts, and seeded Wang–Swendsen–Kotecky MC on $\mathbb{Z}_5^2$.
- `scripts/tamper_tests.py` — `33` adversarial math, inequality, guard, Markdown, and manifest tamper tests.
- `scripts/check_md_hygiene.py` — Math delimiter balance, header structure, and secret/path leak scanner.
- `scripts/build_manifest.py` — Deterministic SHA-256 `manifest.json` builder and verifier.
- `data/` — Deterministic JSON outputs produced by the scripts and C++17 verifier.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `verify.sh` — End-to-end verification pipeline (refuses optimization flags with `exit 2`).

## Reproducing

Requires Python 3 with `sympy`, `python-flint`, and `g++` (ISO C++17). Run from the repository root:

```bash
./verify.sh
```

No primary PDFs, `.tex` sources, or official catalogue files are redistributed in this repository.

## License

Code is licensed under **Apache-2.0** (see [`LICENSE`](LICENSE)). Original prose and derived numerical data are licensed under **CC BY 4.0**. External citations retain their own terms.
