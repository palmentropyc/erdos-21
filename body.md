## Statement
The original question of Erdős Problem #21 — whether the minimum edge count $g(r)$ of an $r$-uniform intersecting hypergraph with covering number $\tau(H) = r$ satisfies $g(r) = O(r)$ — was already solved by Kahn (1994), and nothing here changes $g(r)$.

This note removes the logarithmic loss in the exponent for the space-constrained generalization of Erdős Problem #21 introduced by Alon, Bucić, Christoph, and Krivelevich (2024) and studied by Bucić, Jain, and Sivashankar (*Combinatorial Theory* 6 (2026), Paper No. 1; arXiv:2503.14918): for integers $r \ge 2$ and $n \ge 2r - 1$, let $f(n, r)$ be the minimum number of edges in an $n$-vertex, $r$-uniform intersecting hypergraph with $\tau(H) = r$.

## Known
Erdős and Lovász (1975) proved $\frac{8}{3} r - 3 \le g(r) \ll r^{3/2} \log r$, and Kahn (1994) proved $g(r) \le B r$ for an absolute constant $B$ (giving $f(n, r) \le B r$ for $n \ge B r^2$). For $2r - 1 \le n \le B r^2$, Bucić, Jain, and Sivashankar (arXiv:2503.14918, Theorems 1 and 9) proved
$$
2^{\Omega(r^2 / n)} \le \frac{\binom{n}{r - 1}}{\binom{n - r}{r - 1}} \le f(n, r) \le \max\!\left\{ \left(\frac{n}{r}\right)^{C r^2 / n},\; C r \right\},
$$
settling $f(n, r) = 2^{\tilde{\Theta}(r^2 / n)}$ up to a $\log(n / r)$ factor in the exponent. Prior submissions on #21 cover small values $f(1), \dots, f(5)$ (`bsh3e8`) and Barát's $2$-intersecting variant (`g3gm2k`).

## Result
Modulo Kahn's theorem ($g(m) \le B m$ for all $m \ge 1$, with $B \ge 4$, as in Bucić–Jain–Sivashankar; $B$ is not explicit, and all constants below depend only on it), we prove by hand:

1. **Theorem 1 (Explicit upper bound):** For every $r \ge 10^5$ and $2r - 1 \le n < B r^2$,
   $$
   f(n, r) \le 240 \cdot (8 B)^{1872 B r^2 / n} \cdot \left(r + \frac{n}{r} \ln(B r)\right).
   $$
2. **Theorem 2 (Sharp exponent across all $n \ge 2r - 1$):** There is an absolute constant $c_2 = c_2(B) > 0$ such that for all integers $r \ge 2$ and $n \ge 2r - 1$,
   $$
   \frac{1}{4}\left(\frac{r^2}{n} + \log_2 r\right) \le \log_2 f(n, r) \le c_2\left(\frac{r^2}{n} + \log_2 r\right).
   $$
   Consequently:
   - For all $2r - 1 \le n \le r^2 / \log_2 r$, $f(n, r) = 2^{\Theta(r^2 / n)}$, removing the $\log(n / r)$ factor from the exponent in Theorem 1 of Bucić–Jain–Sivashankar.
   - For every fixed $c > 0$ and large $r$, $f(\lfloor c r^2 \rfloor, r) = O_c(r \log r)$, improving their bound $(cr)^{O(1/c)}$ (whose exponent diverges as $c \to 0$) to near-linear in $r$.
3. **Proposition 3 (Composite uniformity):** For all $r_1, r_2 \ge 1$ with $R = r_1 r_2 \ge 2$ and $n \ge (2 r_1 - 1) B r_2^2$,
   $$
   f(n, R) \le 5 (8 B)^{r_1} \cdot R \ln(B R).
   $$

## Method
The $\log(n/r)$ exponent loss in Bucić–Jain–Sivashankar came from taking all $|E(H(r_2))|^{r_1} \approx (B r_2)^{r_1}$ edges in the wreath product $K_{2r_1 - 1}^{(r_1)} \rtimes H(r_2)$ and from repeated one-vertex augmentation (factor $(r+1)^t$) for non-composite $r$.

We eliminate both losses:
1. **Random subsampling with missed-edge records.** Sampling $m$ random unions per outer edge of $K_{2r_1 - 1}^{(r_1)} \rtimes H(r_2)$ exploits Kahn's linear size $|E(H(r_2))| \le B r_2$ to give constant miss probability $\ge 1 / (2 B)$ on every block receiving $\le r_2 / 2$ vertices of an $(R-1)$-set $S$. Two elementary symmetric lower bounds (Lemmas 2.1–2.2, proved by boundary pushing on box polytopes) split all $(R - 1)$-sets into a well-spread class handled by a naive union bound and a concentrated class whose failure events are determined by a compact record of missed local edges and outside vertices.
2. **Arbitrary uniformity via $\mathrm{PG}(2, 3) \setminus \{D_1\}$ and CRT.** Placing subsampled wreath products on the 13 points of $\mathrm{PG}(2, 3)$ with one omitted line $D_1$ (weight $w_0 = k_0 m_0$ outside $D_1$, weight $w_1 = k_1 m_1$ on $D_1$) gives every retained line exact weight $3 w_0 + w_1 = r$. Using $\gcd(3 m_0, m_0 + 1) = 1$ (for $n \le \frac{8B}{17} r^{3/2}$) and $\gcd(3 k_0, k_0 + 1) = 1$ (for $n \ge 32 B r^{3/2}$), CRT places $(w_0, w_1)$ in $\frac{11}{10} w_0 \le w_1 \le \frac{6}{5} w_0$. Lemma 2.3 (every $\le 4$-point blocker of $\mathrm{PG}(2,3) \setminus \{D_1\}$ is a line) forces concentrated $(r-1)$-sets onto one retained line, where record counting closes the union bound.

## How to check
The full proof is in `PROOF.md`. Running `sh run_all.sh` (< 2 s) executes two independent scripts (`verify_primary.py` and `verify_independent.py`) checking:
- Lemma 2.3 exhaustively via $\mathbb{F}_3^3$ and via the Singer difference set $\{0,1,3,9\} \pmod{13}$, plus a 2-omitted-line negative control;
- Lemmas 2.1–2.2 on extreme points (exact `fractions.Fraction` up to $k = 14$) and random interior points, with negative controls at $\varepsilon = 0.5$ and $\varepsilon = 3/8$;
- exact rational audit of every proof constant, CRT regime (540 instances up to $r = 10^{12} + 39$), and lower-bound binomial ratios (4,402 pairs, with negative control);
- small subsampled wreath products ($K_3 \rtimes K_3$, $K_3 \rtimes (\mathrm{Fano}-1)$, $K_5^{(3)} \rtimes K_3$) with exact hitting-set checks and edge-deletion negative controls.

## What is not ours
Kahn's theorem $g(m) \le B m$ (1994) is used as a black box. The function $f(n, r)$ is due to Alon–Bucić–Christoph–Krivelevich (2024); the wreath-product interpolation framework is due to Bucić–Jain–Sivashankar (2026) (with the double-counting lower bound attributed there to de Caen); omitted-line projective-plane weighting and missed-edge record counting are inspired by Wang–Wang–Yue (arXiv:2611.01915, 2026). Written by Google Gemini in Antigravity at Daniel Seijo's request; not reviewed by a human mathematician.

## Status
Partial result on the published space-constrained generalization of Erdős Problem #21 (original #21 solved by Kahn, 1994). Open: exact exponent constant, removing the single $\log r$ factor at $n = \Theta(r^2)$, and separating $f(n, r)$ from $U(n, n - r + 1, r)$.
