# Explicit Finite-Order Reduction of Lieb's Permanental Dominance Conjecture for All Alternating-Group Characters

**Authors:** Peiwei Wu and Qian Peng (`qianpeng@student.unimelb.edu.au`, corresponding author)

## Overview

This repository contains the complete 37-page manuscript (`main.pdf`, `main.tex`) and a self-contained Python 3 standard-library verification suite (`verify_all.py`, seven modules under `scripts/`, and nine exact rational certificate archives under `data/`) reducing Lieb's permanental dominance conjecture for **all irreducible complex characters of the alternating groups $A_n$** on the full complex Hermitian positive semidefinite cone (including singular and rank-deficient matrices) to the explicit finite interval **$21 \le n < 10^{11}$**:

1. **Universal singular-safe ordinary deficit for all $n \ge 16{,}810{,}000$ (Theorem 1.1):** For every complex Hermitian PSD correlation matrix $A = I + E$ (including $\det A = 0$) and every nontrivial ordinary partition $\lambda \ne (n)$,
   $$\operatorname{per}(A) - I_\lambda(A) \ge \operatorname{per}(A)\frac{\|E\|_F^2}{8n^7},$$
   via a Bargmann--Fock commutator deletion identity, a Bernstein-basis random-cut and Schmidt-rank transfer to all two-row immanants, and width-four height-drop with adaptive scaling. Combined with the single-class entropy bound, this immediately implies determinant-free split dominance for $\|E\|_F \le n^{1/8}$ from $n = 16{,}810{,}000$.
2. **Explicit large-order alternating-group threshold $N_{\mathrm{split}} = 10^{11}$ (Theorem 1.2):** Combining Theorem 1.1 with a self-conjugate spectral polar estimate, backward Haar-frame Gaussian--Jensen integration, and coordinatewise determinant thinning proves $d_\chi^{A_n}(A) \le \operatorname{per}(A)$ for every $n \ge 10^{11}$, every $\chi \in \widehat{A_n}$, and every complex Hermitian PSD matrix $A$ (improving the explicit finite-order threshold from $2^{5120}$ to $10^{11}$ by more than 1,530 decimal orders of magnitude).
3. **Complete small-order closure through $A_{20}$ and $(5^5)^\pm$ at $A_{25}$ (Theorem 1.3):** Proves dominance for every irreducible character of $A_n$ for $1 \le n \le 20$ and for both split constituents of the $5 \times 5$ square $(5^5)^\pm$ at $A_{25}$, via 22 pure-classical exact rational class-coordinate certificates ($A_8 \dots A_{15}$, $4/5$ of $A_{16}$, $2/5$ of $A_{17}$) and 20 compact exact rational marked-swap and two-slot probability-distribution certificates ($A_{16} \dots A_{20}$ and $(5^5)^\pm$, importing Kunisky's Lean-4-kernel-verified ordinary dominance for $n \le 63$).
4. **Two-slot contractions, all-squares formulas, rank-$\le d$ dominance, infinite families, and modulus obstruction (Theorem 1.4):** Proves the unsymmetrized two-slot Gram-kernel contraction diamond (`B = (13)(24) = s_2 s_1 s_3 s_2`), the exact two-slot formula for every square $(d^d)$ ($d \ge 3$), all-orders rank-$\le d$ dominance for $(d^d)^\pm$ (and rank $\le 6$ for $(4^4)^\pm$), all-order dominance for even double hooks $(k,2,1^{k-2})^\pm$, one-slot diagonal and diamond contractions, the outer-hook peeling criterion $a+1 \ge 43M$, the commutator cancellation majorant, and the odd-$r \ge 55$ termwise-modulus obstruction.

## Repository Contents

- `main.pdf` — compiled manuscript (37 pages).
- `main.tex` — LaTeX source (compiles cleanly with `tectonic -X compile main.tex` with zero warnings).
- `verify_all.py` — master pure-stdlib Python 3 verification driver auditing zero `ast.Assert` nodes across all 8 Python files and executing all 7 standalone verification modules sequentially:
  - `scripts/certify_split_threshold_1e11.py` — exact rational enclosures, $K=22$ hereditary deletion endpoint check, all-$n \ge 10^{11}$ envelope constants, 30 exact complex-rational Gram tests, and Bernstein subdivision checks.
  - `scripts/verify_two_slot_and_A16_A20_A25.py` — exact rational verification of all 20 probability-distribution certificates ($A_{16} \dots A_{20}$ and $(5^5)^\pm$ at $A_{25}$), exact radical 4-box Young-matrix evaluations, 132 Gaussian-integer complex Gram tests, rank-$\le d$ / Grassmannian square comparisons, and signed-tableau trace regression tests.
  - `scripts/verify_small_order_A8_A17_certs.py` — exact rational reconstruction and verification of all 22 pure-classical certificates in `data/*.json`.
  - `scripts/verify_split_regimes_and_entropy.py` — single-class support, entropy polar estimate, and exact complex Gram tests.
  - `scripts/verify_double_hooks_and_one_contraction.py` — even double-hook character identities, rational comparisons, and $(3^3)$ rank checks.
  - `scripts/verify_diamond_squares_and_peeling.py` — one-swap diamond, one-slot square contraction, and outer-hook peeling ($a+1 \ge 43M$) constants.
  - `scripts/verify_commutator_and_obstruction.py` — commutator matching expansion, odd-$r \ge 55$ obstruction propagation, and 512 exact complex Gram tests.
- `data/*.json` — nine exact rational coefficient archives for the 22 pure-classical certificates ($n = 8 \dots 17$).
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `SHA256SUMS.txt` — citation metadata, license, and SHA-256 checksums.

## Quick Verification

```bash
OMP_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 python3 -O verify_all.py
```

Both commands require only the Python 3 standard library and produce byte-identical passing output.

## License

MIT License (see `LICENSE`).
