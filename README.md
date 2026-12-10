# Explicit Finite-Order Reduction of Lieb's Permanental Dominance Conjecture for All Alternating-Group Characters

**Authors:** Peiwei Wu and Qian Peng (`qianpeng@student.unimelb.edu.au`, corresponding author)

## Overview

This repository contains the manuscript (`main.pdf`, `main.tex`) and a self-contained standard-library Python 3 verification suite (`verify_all.py`, `scripts/`, and `data/`) establishing the first explicit finite-order reduction of Lieb's permanental dominance conjecture $d_\psi^{A_n}(A) \le \operatorname{per}(A)$ for **all** irreducible complex characters $\psi \in \widehat{A_n}$ of the alternating group on arbitrary complex Hermitian positive semidefinite matrices $A \in \mathbb{C}^{n\times n}$ (singular or nonsingular):

1. **Explicit large-order closure for all alternating characters (Theorem 1.1):** $d_\psi^{A_n}(A) \le \operatorname{per}(A)$ holds unconditionally for every integer $n \ge N_{\mathrm{split}} = 2^{5120}$ ($\approx 1.07 \times 10^{1541}$), every complex Hermitian PSD matrix $A \in \mathbb{C}^{n\times n}$ (with zero determinant or rank lower bound), and every $\psi \in \widehat{A_n}$ (both split and non-split).
2. **Complete small-order closure through $A_{15}$ and partial closures at $A_{16}, A_{17}$ (Theorem 1.2):** $d_\psi^{A_n}(A) \le \operatorname{per}(A)$ holds unconditionally for every $1 \le n \le 15$ and every $\psi \in \widehat{A_n}$, together with $4/5$ of the split shapes of $A_{16}$ (leaving only $(4,4,4,4)^\pm$) and $2/5$ of $A_{17}$. Combined with Theorem 1.1 and ordinary dominance for $n \le 211$ and $n \ge 16{,}810{,}000$, Lieb's conjecture for $A_n$ is reduced to the explicit finite window $16 \le n < 2^{5120}$.
3. **Infinite families, Gram-kernel twirl bounds, and obstruction (Theorem 1.3):**
   - Zero-threshold permanental dominance for all even double hooks $(k,2,1^{k-2})^\pm$ ($k \ge 2$);
   - Exact Gram-kernel diagonal one-contraction inequalities (yielding $Y_\pm((d^d)) \le \tfrac{d+1}{2} I_{\nu_+} - \tfrac{d-1}{2} I_{\nu_-}$ on all squares) and universal two-path Young-lattice diamond split bounds;
   - Universal outer-hook peeling ($a + 1 \ge 43 M$ for any closed self-conjugate inner core $\theta$ of size $M$, in particular all $M \le 15$);
   - Pair-commutator cancellation majorants in the matching-variable space and an explicit rank-$(r+1)$ connected singular Gram obstruction for every odd $r \ge 55$ ruling out all termwise-modulus majorants on the exceptional split class.

## Repository Contents

- `main.pdf` — compiled manuscript (37 pages).
- `main.tex` — LaTeX source (compiles cleanly with `tectonic main.tex` with zero warnings and zero overfull/underfull boxes).
- `verify_all.py` — master pure-stdlib Python 3 verification runner dispatching all six certificate modules in `scripts/`:
  - `scripts/certify_split_threshold_2_5120.py` — exact-rational certification of Theorem 1.1 ($N_{\mathrm{split}} = 2^{5120}$, Taylor brackets for $\log 2$, increasing-numerator enclosures at $L_{\mathrm{hi}} = 2^{12}$, decreasing-in-$L$ normalized bounds at $L = 1$, $L^\beta/n^\gamma$ derivative certificates, and exact complex PSD tests).
  - `scripts/verify_split_regimes_and_entropy.py` — exact-rational certification of Proposition 3.2(i)–(iv) (small-width, large-Frobenius, local ball, masked Wishart, and uniform Shannon-entropy split bound).
  - `scripts/verify_small_order_A8_A17_certs.py` — exact-rational verifier for all 22 pure-classical split-$A_n$ certificates in `data/*.json` (closing 100% of $A_8 \dots A_{15}$, $4/5$ of $A_{16}$ alongside Theorem 1.3(a), and $2/5$ of $A_{17}$).
  - `scripts/verify_double_hooks_and_one_contraction.py` — exact-rational verification of Theorem 1.3(a) (all-order even double hooks $k \ge 7$, Frobenius–Giambelli checks, and complex Gram tests across all ranks $1 \le r \le n$).
  - `scripts/verify_diamond_squares_and_peeling.py` — exact Young-orthogonal verification in $\mathbb{Q}(i,\sqrt{3})$ of Theorem 1.3(b),(c) (diagonal one-contraction, squares, diamond bound, twisted character magnitudes, and outer-hook peeling $a+1 \ge 43M$).
  - `scripts/verify_commutator_and_obstruction.py` — exact-rational verification of Theorem 1.3(d) (commutator cancellation majorant, rank/corank-8 closures, odd-$r \ge 55$ termwise-modulus obstruction, and 512 exact complex Gram tests).
- `data/` — 9 exact rational JSON certificate archives verified by `scripts/verify_small_order_A8_A17_certs.py`.
- `CITATION.cff`, `.zenodo.json`, `LICENSE`, `SHA256SUMS.txt` — citation metadata, license, and SHA-256 checksums.

## Running the Verification Suite

Only the Python 3 standard library is required (no third-party packages; zero `assert` statements; explicit `RuntimeError` guards):

```bash
python3 -I -B verify_all.py
python3 -O verify_all.py
```

Both invocations confirm `0 ast.Assert nodes across 7 Python files` and complete in under one minute (under 60 MB RAM) with byte-identical output and exit code `0`.

## Author Contributions and Use of AI

Peiwei Wu and Qian Peng conceived the research program, posed the problems, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## License

Code and certificate data are released under the MIT License (`LICENSE`); the manuscript text is released under CC-BY-4.0.
