# Erdős Problem #21 — Sharp Exponent for Space-Constrained Erdős–Lovász Hypergraphs

The original question of Erdős Problem #21 ($g(r) = O(r)$) was solved by Kahn (1994). This repository proves an all-$n$, all-$r$ upper bound for the space-constrained variant $f(n, r)$ of Alon–Bucić–Christoph–Krivelevich (2024) and Bucić–Jain–Sivashankar (*Combinatorial Theory* 6 (2026), arXiv:2503.14918): for all $r \ge 2$ and $n \ge 2r - 1$, $\log_2 f(n, r) = \Theta(r^2 / n + \log_2 r)$. In particular, $f(n, r) = 2^{\Theta(r^2 / n)}$ for all $2r - 1 \le n \le r^2 / \log_2 r$ (removing the $\log(n/r)$ loss in the exponent of Bucić–Jain–Sivashankar), and $f(\lfloor c r^2 \rfloor, r) = O_c(r \log r)$ for every fixed $c > 0$.

## Contents
- `PROOF.md`: complete self-contained hand proof (modulo Kahn's linear bound $g(m) \le B m$; all constants depend only on Kahn's $B$, which is not explicit).
- `body.md`: concise summary of the statement, known bounds, result, method, and checks.
- `verify_primary.py`: primary verification script ($\mathrm{PG}(2,3)$ via $\mathbb{F}_3^3$, elementary symmetric bounds, small subsampled wreath realizations, CRT/regime grid, and negative controls).
- `verify_independent.py`: independent exact-rational verification ($\mathrm{PG}(2,3)$ via Singer difference set $\{0,1,3,9\} \pmod{13}$, `fractions.Fraction` audit of every proof inequality, lower-bound check, and negative controls).
- `run_all.sh`: runs both verification scripts and writes outputs to `logs/` (under 2 seconds total).
- `NOTES.md`: prior-art search log, failed attempts, and doubts.

## Reproduction
```sh
sh run_all.sh
```

## Use of AI
This work was produced by Google Gemini in Antigravity at Daniel Seijo's request, including the proof discovery, write-up, and verification scripts. The finite combinatorial lemmas, rational inequalities, regime parameterizations, and small wreath-product realizations were verified by two independent Python scripts with positive and negative controls, and the manuscript has not been reviewed by a human mathematician.
