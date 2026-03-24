# The Accumulator Framework for the Collatz Conjecture

**Algebraic Structure, Proof Barriers, and the 3n+q Extension**

Christopher T.M. Clack  
March 2026

---

## Overview

This repository contains the manuscript, verification code, and computational
data for the paper *"The Accumulator Framework for the Collatz Conjecture."*

The paper develops a unified framework yielding:

1. **Exact independence** of successive cycle types via an affine bijection on
   residue-class strata (Theorem 4.1–4.3)
2. **A quantified 12.82× proof barrier** showing accumulator-tracking methods
   cannot resolve the conjecture (Theorem 7.2)
3. **A sieve to K = 30** eliminating 97.8% of candidate counterexamples, with
   box-counting dimension ≤ 0.922 for the forever-stuck set (Theorem 9.3,
   Corollary 9.4)
4. **A cycle dichotomy** for the 3n+q family, classifying every periodic orbit
   and identifying q = 1 as uniquely unconstrained (Theorem 14.3)
5. **An equivalence** between the conjecture and a Weyl-type equidistribution
   statement (Theorem 13.11)

The paper does not claim to prove the Collatz conjecture.

## Repository structure

```
├── README.md                  This file
├── consolidated_v2.tex        LaTeX source
├── consolidated_v2.pdf        Compiled manuscript
├── cover_letter.txt           Cover letter for journal submission
└── code/
    ├── verify_all.py          Main verification suite (12 checks)
    ├── sieve30.c              Sieve computation K=3..30 (C, 128-bit)
    ├── deficit_compute.c      Worst-case deficit D*(B) (C, 128-bit)
    ├── carry_mixing.c         Carry-chain mixing analysis (C)
    ├── rigorous_audit_unified.py  Theorem-by-theorem audit (25 checks)
    └── verify_3nq_fixed.py    3n+q cycle dichotomy verification (108 checks)
```

## Verification results

Every numerical claim in the paper is verified by the accompanying code.

| Script | Checks | Result | What it verifies |
|--------|--------|--------|-----------------|
| `verify_all.py` | 12 | All pass | Affine formula, bijection, independence, random walk constants, Cramér rate I(0) = 0.1465, contraction, self-defeating mechanism, 12.82× barrier, sieve K = 4–20 |
| `sieve30.c` | K = 3–30 | All match | Sieve survivor counts; cross-validated against `verify_all.py` for K ≤ 20 |
| `deficit_compute.c` | B = 3–62 | All match | D*(B), champion integers, heavy-cycle enrichment ratios |
| `carry_mixing.c` | — | Confirmed | Zero contamination, primitive root, batch equidistribution χ² ≈ 1.0, bit-window independence |
| `rigorous_audit_unified.py` | 25 | All pass | Full theorem-by-theorem audit of the paper |
| `verify_3nq_fixed.py` | 108 | All pass | Cycle dichotomy, Diophantine filter, scaling identity, universal fixed point, q = 5 and q = 13 examples |

## Running the code

### Requirements

- **Python 3.8+** with NumPy and SciPy (for `verify_all.py` and
  `rigorous_audit_unified.py`)
- **GCC** with `__uint128_t` support (standard on Linux/macOS, for the C
  programs)

### Python scripts

```bash
cd code

# Main verification suite (~2 min)
python3 verify_all.py

# Rigorous audit (~1 min)
python3 rigorous_audit_unified.py

# 3n+q verification (~5 min for full; ~30s with --quick)
python3 verify_3nq_fixed.py
python3 verify_3nq_fixed.py --quick
```

### C programs

```bash
cd code

# Sieve computation (K=3 to 30, ~6 seconds)
gcc -O3 -march=native -o sieve30 sieve30.c -lm
./sieve30

# Deficit computation (exact to B=30, sampled to B=62, ~5 min)
gcc -O3 -march=native -o deficit_compute deficit_compute.c -lm
./deficit_compute

# Carry-chain mixing analysis (<1 second)
gcc -O3 -march=native -o carry_mixing carry_mixing.c -lm
./carry_mixing
```

## Key numerical constants

All computed independently and cross-validated:

| Constant | Value | Source |
|----------|-------|--------|
| E[X] (mean margin) | 0.830075 | `verify_all.py` |
| Pr(X < 0) | 0.286275 | `verify_all.py` |
| I(0) (Cramér rate) | 0.1465 | `verify_all.py` |
| γ (bit-budget ratio) | 0.3691 | `verify_all.py` |
| Gap factor | 12.82× | `verify_all.py` |
| dim_box(F) | ≤ 0.922 | `verify_all.py` |
| \|S₃₀\| (sieve survivors) | 11,759,296 | `sieve30.c` |
| D*(20) | 14.307 | `deficit_compute.c` |
| D*(22) | 15.644 | `deficit_compute.c` |

## Notes on conventions

The "Stuck cycles" column in the paper's deficit table (Table 3) counts cycles
where the accumulator remained non-positive, excluding the recovery cycle. The
code (`deficit_compute.c`) counts total cycles including recovery, so its
values are consistently one greater.

## Citation

```bibtex
@article{clack2026collatz,
  title   = {The Accumulator Framework for the {C}ollatz Conjecture:
             Algebraic Structure, Proof Barriers,
             and the $3n+q$ Extension},
  author  = {Clack, Christopher T. M.},
  year    = {2026},
  note    = {Submitted to \textit{Experimental Mathematics}}
}
```

## Licence

The code in this repository is released under the MIT Licence. The manuscript
is copyright © 2026 Christopher T.M. Clack.

## Acknowledgement

The author thanks the anonymous referees for their comments.
