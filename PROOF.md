# Removing the Logarithmic Factor in the Exponent for Space-Constrained Erdős–Lovász Hypergraphs (Erdős Problem #21)

## 1. Statement and Background

Let $H = (V, E)$ be a finite hypergraph (simple, without repeated edges). A hypergraph is *$r$-uniform* if every edge has size $r$, and *intersecting* if every two edges share at least one vertex. A *cover* (or *transversal*) of $H$ is a subset $S \subseteq V$ meeting every edge of $H$; the *covering number* $\tau(H)$ is the minimum size of a cover. Since any edge of an intersecting $r$-uniform hypergraph is itself a cover, we always have $\tau(H) \le r$. Following Bucić, Jain, and Sivashankar [BJS26], we call an $r$-uniform intersecting hypergraph *critical* if $\tau(H) = r$.

In the paper introducing the local lemma, Erdős and Lovász [ErLo75] asked for the minimum number of edges $g(r)$ in a critical $r$-uniform hypergraph (Erdős Problem #21), proved $\frac{8}{3}r - 3 \le g(r) \ll r^{3/2}\log r$, and conjectured that $g(r) = O(r)$. This original question was settled in the affirmative by Kahn [Ka94] (see also [Ka92b] for $O(r\log r)$). Recent lower bounds on $g(r)$ appear in Sivashankar [Si26] and Osman [Os26].

Motivated by Bollobás's "power of many colours" problem, Alon, Bucić, Christoph, and Krivelevich [ABCK24] introduced the space-constrained version of Erdős Problem #21: for integers $r \ge 2$ and $n \ge 2r - 1$, let $f(n, r)$ denote the minimum number of edges in an $n$-vertex critical $r$-uniform hypergraph (with isolated vertices allowed, so $f(n, r)$ is non-increasing in $n$). For $n \le 2r - 2$, any $(r - 1)$-set is a cover, so no such hypergraph exists; for $n = 2r - 1$, one must take the complete $r$-uniform hypergraph $K_{2r-1}^{(r)}$, giving $f(2r-1, r) = \binom{2r-1}{r}$; and for $n \ge B r^2$ (where $B$ is Kahn's constant), Kahn's construction yields $f(n, r) \le B r$.

Bucić, Jain, and Sivashankar [BJS26] (arXiv:2503.14918, *Combinatorial Theory* 6 (2026), Paper No. 1) studied $f(n, r)$ across the full transition range $2r - 1 \le n \le B r^2$. Combining a double-counting lower bound (Equation (1) of [BJS26]) with a deterministic wreath-product construction plus one-by-one vertex augmentation (Theorem 9 of [BJS26]), they proved
$$
\frac{\binom{n}{r-1}}{\binom{n-r}{r-1}} \le f(n, r) \le \max\!\left\{\left(\frac{n}{r}\right)^{C r^2 / n},\; C r\right\},
$$
settling $f(n, r) = 2^{\tilde{\Theta}(r^2 / n)}$ up to a $\log(n / r)$ factor in the exponent.

### Main Results

**All constants below depend only on Kahn's constant $B$.** Kahn's theorem is used as a black box and $B$ is not explicit, so $c_2$ in Theorem 2 is an absolute constant without a numerical value; every other number in the statements is explicit.

All theorems below are proved by hand modulo Kahn's theorem [Ka94] (the same black-box input used in [BJS26]). Let $B \ge 4$ be a constant from Kahn's theorem such that for every integer $m \ge 1$ there exists a critical $m$-uniform hypergraph $H(m)$ with $|E(H(m))| \le B m$ and (after removing isolated vertices) $|V(H(m))| \le B m^2$. (For $m = 1$, take a single 1-edge; for $2 \le m < r_0$, increase $B$ if needed so that $\binom{2m-1}{m} \le B m$.)

**Theorem 1 (Explicit upper bound removing the logarithmic exponent loss).**
*Let $B \ge 4$ be as above. Then:*
1. *For all integers $r \ge 2$ and $n \ge B r^2$, $f(n, r) \le B r$.*
2. *For all integers $r \ge 10^5$ and $2r - 1 \le n < B r^2$,*
$$
f(n, r) \le 240 \cdot (8 B)^{1872 B r^2 / n} \cdot \left(r + \frac{n}{r}\ln(B r)\right).
$$

**Theorem 2 (Sharp order of $\log f(n, r)$ across the entire range).**
*There exist absolute constants $c_1, c_2 > 0$ (with $c_1 = 1/4$) such that for every integer $r \ge 2$ and every integer $n \ge 2r - 1$,*
$$
\frac{1}{4}\left(\frac{r^2}{n} + \log_2 r\right) \le \log_2 f(n, r) \le c_2 \left(\frac{r^2}{n} + \log_2 r\right).
$$
*In particular:*
- *For all $r \ge 2$ and $2r - 1 \le n \le r^2 / \log_2 r$, we have $f(n, r) = 2^{\Theta(r^2 / n)}$, removing the $\log(n / r)$ factor from the exponent in Theorem 1 of [BJS26].*
- *For every fixed constant $c > 0$ and all sufficiently large $r$, we have $f(\lfloor c r^2 \rfloor, r) = O_c(r \log r)$, improving the polynomial bound $(cr)^{O(1/c)}$ of [BJS26] (whose degree diverges as $c \to 0$) to near-linear in $r$.*

We also record the cleaner standalone bound for composite uniformities that arises directly from our core random-subsampling method:

**Proposition 3 (Subsampled wreath-product bound for composite uniformity).**
*For all integers $r_1, r_2 \ge 1$ with $R = r_1 r_2 \ge 2$ and every $n \ge (2 r_1 - 1) B r_2^2$,*
$$
f(n, R) \le 5 (8 B)^{r_1} \cdot R \ln(B R).
$$

### Idea of the Proof

In [BJS26], the $\log(n/r)$ loss in the exponent comes from two sources:
1. Taking the full wreath product $K_{2r_1 - 1}^{(r_1)} \rtimes H(r_2)$ multiplies $|E(H(r_2))| \le B r_2$ to the power $r_1$, producing $(B r_2)^{r_1} = (n/r)^{O(r^2/n)}$.
2. Removing the divisibility condition $r_1 \mid r$ by repeated one-vertex augmentation (Lemma 8 of [BJS26]) multiplies the edge count by $(r + 1)^t$, which again inserts a $\log r$ factor into the exponent when $n \gg r^{3/2} / \sqrt{\log r}$.

We eliminate both losses simultaneously:
1. **Random subsampling with missed-edge record counting.** Inside $K_{2r_1 - 1}^{(r_1)} \rtimes H(r_2)$, we independently sample $m$ random unions per outer edge $e \in \binom{[2r_1 - 1]}{r_1}$. Because Kahn's family has *linear* size $|E(H(r_2))| \le B r_2$ (unlike a projective plane, which has quadratic size), every block receiving at most $r_2 / 2$ vertices of a candidate $(R-1)$-set $S$ misses a random local edge with *constant* probability $\ge 1 / (2 B)$. Using two elementary symmetric polynomial lower bounds (Lemmas 2.1 and 2.2), any $(R-1)$-set $S$ either has an exponentially large miss-probability sum (handled by a naive union bound over $\binom{n}{R-1}$) or is sharply concentrated on $r_1$ blocks, where the failure event is determined by a compact record of missed local edges and outside vertices (inspired by the record-counting technique of Wang, Wang, and Yue [WWY26]). This yields $(8B)^{r_1} \cdot O(R \ln(BR))$ edges instead of $(4B r_2)^{r_1}$.
2. **Divisibility via a punctured projective plane $\mathrm{PG}(2, 3) \setminus \{D_1\}$ and Chinese Remainder Theorem.** To handle arbitrary (even prime) $r$ without one-by-one augmentation, we place our subsampled wreath products on the 13 points of the projective plane $\mathrm{PG}(2, 3)$ with one omitted line $D_1$ (a 12-line incidence structure; compare the omitted-line weighting method of [WWY26]). Giving the 9 points outside $D_1$ weight $w_0 = k_0 m_0$ and the 4 points on $D_1$ weight $w_1 = k_1 m_1$ gives every retained line exact weight $3 w_0 + w_1 = r$. Because $\gcd(3 k_0, k_0 + 1) = 1$ (when $k_0 \not\equiv 2 \pmod 3$) and $\gcd(3 m_0, m_0 + 1) = 1$ (when $m_0 \not\equiv 2 \pmod 3$), the Chinese Remainder Theorem always produces valid positive weights in the safe ratio window $\frac{11}{10} w_0 \le w_1 \le \frac{6}{5} w_0$, with one parameterization covering $n \le \frac{8B}{17} r^{3/2}$ and the dual parameterization covering $n \ge 32 B r^{3/2}$.

---

## 2. Preliminary Lemmas

All lemmas in this section are proved completely from first principles.

### 2.1. Elementary Symmetric Polynomial Bounds

For $x = (x_1, \dots, x_N) \in \mathbb{R}^N$ and $0 \le k \le N$, let
$$
e_k(x_1, \dots, x_N) := \sum_{I \in \binom{[N]}{k}} \prod_{v \in I} x_v
$$
be the $k$-th elementary symmetric polynomial (with $e_0 \equiv 1$ and $e_k \equiv 0$ for $k < 0$).

**Lemma 2.1 (Full-box lower bound).**
*Let $N \ge k \ge 1$ be integers and $\delta \in (0, 1]$. For every $x \in [0, 1]^N$ satisfying $\sum_{v=1}^N x_v \ge k - 1 + \delta$, we have*
$$
e_k(x_1, \dots, x_N) \ge \delta.
$$

*Proof.* Since $e_k$ is non-decreasing in each coordinate on $[0, 1]^N$, by decreasing coordinates if necessary we may assume $\sum_{v=1}^N x_v = k - 1 + \delta$. The polytope $P = \{x \in [0, 1]^N : \sum_{v=1}^N x_v = k - 1 + \delta\}$ is compact and $e_k$ is continuous, so $e_k$ attains its minimum on $P$. Among all minimizers on $P$, choose $y \in P$ with the fewest coordinates strictly inside $(0, 1)$.

Suppose for contradiction that $y$ has two distinct indices $i \ne j$ with $y_i, y_j \in (0, 1)$. Fixing all coordinates other than $i, j$ and letting $s = y_i + y_j \in (0, 2)$, we write
$$
e_k(y) = A + B(y_i + y_j) + C y_i y_j,
$$
where $A = e_k(y_{\setminus\{i,j\}})$, $B = e_{k-1}(y_{\setminus\{i,j\}})$, and $C = e_{k-2}(y_{\setminus\{i,j\}}) \ge 0$. Define $y' \in P$ by replacing $(y_i, y_j)$ with $(y_i', y_j') = (\min(1, s), \max(0, s - 1))$. Then $y_i' + y_j' = s$. If $s \le 1$, then $y_i' y_j' = 0 < y_i y_j$; if $s > 1$, then $(1 - y_i)(1 - y_j) > 0$ gives $y_i y_j > s - 1 = y_i' y_j'$. Since $C \ge 0$, we have $e_k(y') \le e_k(y)$, while $y'$ has strictly fewer coordinates in $(0, 1)$, contradicting the choice of $y$.

Hence $y$ has at most one coordinate in $(0, 1)$, and all other coordinates lie in $\{0, 1\}$. If $\delta < 1$, then $\sum_{v=1}^N y_v = k - 1 + \delta$ forces $y$ to consist of exactly $k - 1$ ones, one coordinate equal to $\delta$, and $N - k$ zeros, giving $e_k(y) = 1^{k-1} \cdot \delta = \delta$. If $\delta = 1$, then $y$ consists of $k$ ones and $N - k$ zeros, giving $e_k(y) = 1 = \delta$. $\square$

**Lemma 2.2 (Truncated-box lower bound).**
*Let $k \ge 2$ be an integer and let $\varepsilon \in [0, 1/4]$. Suppose $x = (x_1, \dots, x_{2k-1})$ satisfies:*
- *$x_v \in [0, 1/2]$ for $1 \le v \le k + 1$,*
- *$x_v \in [0, 1]$ for $k + 2 \le v \le 2k - 1$,*
- *$\sum_{v=1}^{2k-1} x_v \ge k - 1 - \varepsilon$.*

*Then $e_k(x_1, \dots, x_{2k-1}) \ge 1/8$. (Moreover, when $\varepsilon = 0$, $e_k(x) \ge 1/4$; when $\varepsilon = 1/10$, $e_k(x) \ge 1/5$.)*

*Proof.* Decreasing coordinates if needed, assume $\sum_{v=1}^{2k-1} x_v = k - 1 - \varepsilon$. Let $u_v = 1/2$ for $1 \le v \le k + 1$ and $u_v = 1$ for $k + 2 \le v \le 2k - 1$. On the compact polytope $Q = \{x \in \prod_{v=1}^{2k-1} [0, u_v] : \sum x_v = k - 1 - \varepsilon\}$, pick a minimizer $y$ of $e_k$ with the fewest coordinates strictly inside $(0, u_v)$.

If two indices $i \ne j$ satisfied $y_i \in (0, u_i)$ and $y_j \in (0, u_j)$, fix all other coordinates and set $s = y_i + y_j$. Keeping $y_i + y_j = s$, the product $y_i y_j$ is strictly concave in $y_i$ and therefore strictly decreases when $(y_i, y_j)$ is moved to an endpoint of the segment $\{ (t, s - t) : t \in [0, u_i],\; s - t \in [0, u_j] \}$, where at least one of $y_i, y_j$ hits its boundary $\{0, u_i\}$ or $\{0, u_j\}$. Since $C = e_{k-2}(y_{\setminus\{i,j\}}) \ge 0$, this weakly decreases $e_k$ and strictly reduces the number of strictly interior coordinates, a contradiction.

Thus $y$ has at most one strictly interior coordinate $z$. Let $p \in \{0, \dots, k - 2\}$ be the number of coordinates in $\{k + 2, \dots, 2k - 1\}$ equal to $1$, let $q \in \{0, \dots, k + 1\}$ be the number of coordinates in $\{1, \dots, k + 1\}$ equal to $1/2$, and let $d := k - p \ge 2$. Note that every subset of $p$ ones and $d$ halves contributes $\binom{q}{d} 2^{-d}$ to $e_k(y)$.

We first record two elementary inequalities for all integers $d \ge 3$:
$$
a_d := \binom{2d - 3}{d} 2^{-d} \ge \frac{1}{8}, \qquad b_d := \frac{3}{4} \binom{2d - 4}{d - 1} 2^{-(d-1)} \ge \frac{3}{16} > \frac{1}{8}.
$$
At $d = 3$, $a_3 = \binom{3}{3} 2^{-3} = 1/8$ and $b_3 = \frac{3}{4}\binom{2}{2} 2^{-2} = 3/16$. For $d \ge 3$,
$$
\frac{a_{d+1}}{a_d} = \frac{(2d-1)(d-1)}{(d+1)(d-2)} > 1, \qquad \frac{b_{d+1}}{b_d} = \frac{(d-1)(2d-3)}{d(d-2)} > 1,
$$
since $(2d-1)(d-1) - (d+1)(d-2) = (d-1)^2 + 2 > 0$ and $(d-1)(2d-3) - d(d-2) = d^2 - 3d + 3 > 0$. Thus both $a_d$ and $b_d$ are strictly increasing for $d \ge 3$ (and note $a_3 = 1/8$, while for $d \ge 4$, $a_d \ge a_4 = 5/16 > 1/5$).

We now check the three possibilities for the interior coordinate $z$:

- **Case 1 ($z$ absent, so $p + q/2 = k - 1 - \varepsilon$, i.e. $q = 2d - 2 - 2\varepsilon$).**
  Since $q$ is an integer and $2\varepsilon \in [0, 1/2]$, this forces $\varepsilon = 0$ and $q = 2d - 2$. For $d = 2$ we have $q = 2$ and $e_k(y) = (1/2)^2 = 1/4$. For $d \ge 3$ we have $q = 2d - 2 > 2d - 3$, so $e_k(y) \ge \binom{2d-2}{d} 2^{-d} \ge \binom{4}{3} 2^{-3} = 1/2$ (monotonic since the $d \to d + 1$ ratio is $\frac{d(2d-1)}{d^2-1} > 1$).

- **Case 2 ($z \in (0, 1/2)$ lies in $\{1, \dots, k + 1\}$, so $q/2 + z = d - 1 - \varepsilon$).**
  Note that $\varepsilon = 0$ cannot occur here, since $2z = 2d - 2 - q$ would be an integer.
  - If $d = 2$: then $q/2 + z = 1 - \varepsilon \in [3/4, 1]$. Since $z \in (0, 1/2)$, the only possible integer value of $q$ is $q = 1$, giving $z = \frac{1}{2} - \varepsilon \in [1/4, 1/2)$. Taking the $k - 2$ ones, the single half, and $z$ gives $e_k(y) = \frac{1}{2}(\frac{1}{2} - \varepsilon) \ge \frac{1}{8}$ (and equals $1/5$ when $\varepsilon = 1/10$, and $1/4$ is approached as $\varepsilon \to 0$).
  - If $d \ge 3$: since $z < 1/2$ and $2\varepsilon \le 1/2$, we have $q = 2d - 2 - 2\varepsilon - 2z > 2d - 3.5$, so the integer $q$ satisfies $q \ge 2d - 3$. Hence $e_k(y) \ge \binom{q}{d} 2^{-d} \ge a_d \ge 1/8$. (When $\varepsilon = 1/10$ and $d = 3$, if $q = 3$ then $z = 2 - 0.1 - 1.5 = 0.4$, so $e_k(y) = \binom{3}{3} 2^{-3} + \binom{3}{2} 2^{-2} \cdot 0.4 = 0.125 + 0.3 = 0.425 > 1/5$; if $q \ge 4$ then $e_k(y) \ge \binom{4}{3} 2^{-3} = 1/2 > 1/5$.)

- **Case 3 ($z \in (0, 1)$ lies in $\{k + 2, \dots, 2k - 1\}$, so $p \le k - 3$, $d \ge 3$, and $q/2 + z = d - 1 - \varepsilon$).**
  Since $z < 1$ and $2\varepsilon \le 1/2$, we have $q = 2d - 2 - 2\varepsilon - 2z > 2d - 4.5$, so the integer $q$ satisfies $q \ge 2d - 4$.
  - If $q \ge 2d - 3$, then $e_k(y) \ge a_d \ge 1/8$ (and for $d = 3, q = 3$ we get $z = 0.5 - \varepsilon \ge 0.25$, so $e_k(y) = 1/8 + 3(1/4) z \ge 5/16 > 1/4$).
  - If $q = 2d - 4$, then $z = (d - 1 - \varepsilon) - (d - 2) = 1 - \varepsilon \ge 3/4$. Taking all $p$ ones, $z$, and $d - 1$ of the $2d - 4$ halves (possible since $d \ge 3 \implies d - 1 \le 2d - 4$) gives $e_k(y) \ge z \binom{2d-4}{d-1} 2^{-(d-1)} \ge b_d \ge 3/16 > 1/8$ (and for $\varepsilon = 1/10$, $z = 9/10$ gives $\ge \frac{9}{10} \cdot \frac{1}{4} = 0.225 > 1/5$; for $\varepsilon = 0$, $z = 1$ is excluded since $z < 1$).

This completes all cases. $\square$

### 2.2. Blocking Sets in the Punctured Projective Plane $\mathrm{PG}(2, 3) \setminus \{D_1\}$

Let $\Pi = (I, \mathcal{L}_0)$ be the projective plane $\mathrm{PG}(2, 3)$ of order $3$, with $|I| = 13$ points and $|\mathcal{L}_0| = 13$ lines, each line containing $4$ points and each point lying on $4$ lines. Fix one omitted line $D_1 \in \mathcal{L}_0$ and define the $12$ *retained lines* $\mathcal{L} := \mathcal{L}_0 \setminus \{D_1\}$. Every retained line $L \in \mathcal{L}$ intersects $D_1$ in exactly one point and contains exactly $3$ points outside $D_1$.

**Lemma 2.3 (Blocking sets of size $\le 4$ in $\mathrm{PG}(2, 3) \setminus \{D_1\}$).**
*Every point set $U \subseteq I$ with $|U| \le 4$ that intersects every retained line $L \in \mathcal{L}$ is a line of $\mathrm{PG}(2, 3)$ (i.e., $U \in \mathcal{L}_0$).*

*Proof.* Suppose for contradiction that $|U| = u \le 4$, $U$ meets all $12$ lines in $\mathcal{L}$, and $U \notin \mathcal{L}_0$. Then every line of $\mathcal{L}_0$ contains at most $3$ points of $U$. Let $h := \max_{L \in \mathcal{L}_0} |U \cap L| \le 3$, attained by some line $L_0$.
- If $h \le 1$, then $u \le 1$, so $U$ meets at most $4$ lines of $\mathcal{L}_0$ and misses at least $8$ lines of $\mathcal{L}$.
- If $h = 3$, then $|U \setminus L_0| \le 1$. Pick the unique point $x \in L_0 \setminus U$. The $3$ lines through $x$ other than $L_0$ are pairwise disjoint outside $x$, so at most $|U \setminus L_0| \le 1$ of them intersects $U$. Thus at least $2$ of them are disjoint from $U$; at most one can equal $D_1$, so at least one retained line is disjoint from $U$.
- If $h = 2$, then no three points of $U$ are collinear. Every pair of points of $U$ determines a distinct secant ($\binom{u}{2}$ lines), and each point of $U$ lies on $4 - (u - 1) = 5 - u$ tangent lines. Thus $U$ meets exactly $\binom{u}{2} + u(5 - u) = u(9 - u)/2$ lines of $\mathcal{L}_0$. For $u \le 4$, $u(9 - u)/2 \le 10 < 12 = |\mathcal{L}|$, so at least $2$ retained lines miss $U$.

In all cases we reach a contradiction. $\square$

### 2.3. Local Miss Probability in a Critical Hypergraph

**Lemma 2.4 (Local miss count).**
*Let $m \ge 1$ be an integer, $B > 0$, and let $H$ be an $m$-uniform critical hypergraph ($\tau(H) = m$) with $|E(H)| \le B m$. For any subset $S \subseteq V(H)$ of size $s$, let $M(S) := \{f \in E(H) : f \cap S = \emptyset\}$. Then*
$$
|M(S)| \ge (m - s)_+ \qquad \text{and} \qquad \frac{|M(S)|}{|E(H)|} \ge \frac{(m - s)_+}{B m}.
$$

*Proof.* The statement is trivial if $s \ge m$. If $s < m$, choosing one vertex from each edge in $M(S)$ and adjoining these vertices to $S$ produces a cover of $H$ of size at most $s + |M(S)|$. Since $\tau(H) = m$, we get $s + |M(S)| \ge m$, i.e., $|M(S)| \ge m - s$. Dividing by $|E(H)| \le B m$ gives the second inequality. $\square$

---

## 3. Proof of Proposition 3 (Composite Wreath Subsampling)

*Proof of Proposition 3.* Let $r_1, r_2 \ge 1$ with $R = r_1 r_2 \ge 2$ and $n \ge (2 r_1 - 1) B r_2^2$.
- If $r_1 = 1$, then $r_2 = R \ge 2$ and $n \ge B R^2$, so padding Kahn's hypergraph $H(R)$ with isolated vertices gives $f(n, R) \le B R < 5 (8B) R \ln(B R)$.
- If $r_2 = 1$, then $r_1 = R \ge 2$ and $n \ge (2 R - 1) B \ge 2 R - 1$, so padding $K_{2R - 1}^{(R)}$ gives $f(n, R) \le \binom{2R-1}{R} < 4^R < 5 (8B)^R R \ln(B R)$.

Assume henceforth that $r_1 \ge 2$ and $r_2 \ge 2$. Take $2 r_1 - 1$ pairwise disjoint copies $V_1, \dots, V_{2r_1 - 1}$ of $V(H(r_2))$, each equipped with a copy $H_v$ of Kahn's critical $r_2$-uniform hypergraph $H(r_2)$ ($|E(H_v)| \le B r_2$, $|V_v| \le B r_2^2$, $\tau(H_v) = r_2$). Put $V := \bigsqcup_{v=1}^{2r_1 - 1} V_v$, so $|V| \le (2r_1 - 1) B r_2^2 \le n$. Let $H_1 = K_{2r_1 - 1}^{(r_1)}$ have edge set $\binom{[2r_1 - 1]}{r_1}$. For each $e \in E(H_1)$, let $H_e := \{ \bigcup_{v \in e} f_v : f_v \in E(H_v) \text{ for all } v \in e \}$. Every edge in $\bigcup_{e \in E(H_1)} H_e$ has size $r_1 r_2 = R$, and any two such edges intersect: their outer edges $e, e' \in \binom{[2r_1 - 1]}{r_1}$ share some $v \in e \cap e'$ by the pigeonhole principle, and their local edges in $H_v$ intersect.

Set
$$
m := \left\lceil (2 B)^{r_1} r_2 \cdot \big( r_1 \ln 4 + 4 \ln(B R) + 3 \big) \right\rceil.
$$
For each $e \in E(H_1)$, draw $m$ edges independently and uniformly at random (with replacement) from $H_e$ (equivalently, independently choose $f_v \in E(H_v)$ uniformly for each $v \in e$), and let $\mathcal{F}$ be the set of distinct sampled edges. Then $\mathcal{F}$ is $R$-uniform and intersecting, lives on $|V| \le n$ vertices, and satisfies $|\mathcal{F}| \le m \binom{2r_1 - 1}{r_1} \le m \cdot 4^{r_1}$.

We show that $\Pr[\tau(\mathcal{F}) \le R - 1] < 1$. Fix any $S \in \binom{V}{R - 1}$. For each $v \in [2r_1 - 1]$, put $S_v := S \cap V_v$, $s_v := |S_v|$, $M_v(S) := \{f \in E(H_v) : f \cap S_v = \emptyset\}$, $d_v := |M_v(S)|$, $p_v := d_v / |E(H_v)|$, and $x_v := (r_2 - s_v)_+ / r_2 \in [0, 1]$. By Lemma 2.4, $d_v \ge (r_2 - s_v)_+$ and $p_v \ge x_v / B$. Moreover,
$$
\sum_{v=1}^{2r_1 - 1} x_v \ge \frac{1}{r_2} \sum_{v=1}^{2r_1 - 1} (r_2 - s_v) = (2r_1 - 1) - \frac{R - 1}{r_2} = r_1 - 1 + \frac{1}{r_2}.
$$
Since all $m \binom{2r_1 - 1}{r_1}$ draws are independent and a draw from $H_e$ avoids $S$ with probability $\prod_{v \in e} p_v$, we have
$$
\Pr[S \text{ covers } \mathcal{F}] = \prod_{e \in E(H_1)} \left(1 - \prod_{v \in e} p_v\right)^m \le \exp\!\big(-m \cdot \Sigma(S)\big),
$$
where $\Sigma(S) := \sum_{e \in E(H_1)} \prod_{v \in e} p_v$. Relabel the blocks so that $s_1 \ge s_2 \ge \dots \ge s_{2r_1 - 1}$ and split $\binom{V}{R - 1}$ into two classes:

- **Case 1 ($s_{r_1 + 1} \le r_2 / 2$).**
  For every $u \in \{r_1 + 1, \dots, 2r_1 - 1\}$, Lemma 2.4 gives $p_u \ge (r_2 - s_u)/(B r_2) \ge 1/(2 B)$. Consider the $r_1$ distinct edges $e_v := \{v\} \cup \{r_1 + 1, \dots, 2r_1 - 1\} \in E(H_1)$ for $v \in \{1, \dots, r_1\}$. Then
  $$
  \Sigma(S) \ge \sum_{v=1}^{r_1} p_v \prod_{u = r_1 + 1}^{2r_1 - 1} p_u \ge \sum_{v=1}^{r_1} \frac{d_v}{B r_2} \cdot \left(\frac{1}{2 B}\right)^{r_1 - 1} = \frac{2 D_1}{(2 B)^{r_1} r_2},
  $$
  where $D_1 := \sum_{v=1}^{r_1} d_v$. Letting $a := \sum_{u = r_1 + 1}^{2r_1 - 1} s_u$, we have $\sum_{v=1}^{r_1} s_v = R - 1 - a = r_1 r_2 - 1 - a$, so
  $$
  D_1 = \sum_{v=1}^{r_1} d_v \ge \sum_{v=1}^{r_1} (r_2 - s_v)_+ \ge \sum_{v=1}^{r_1} (r_2 - s_v) = r_1 r_2 - (r_1 r_2 - 1 - a) = 1 + a.
  $$
  Crucially, the event $\{S \text{ covers } \mathcal{F}\}$ depends only on the tuple $(M_1(S), \dots, M_{2r_1 - 1}(S))$, which is completely determined by the record
  $$
  \Phi(S) := \Big( T,\; (M_v(S))_{v \in T},\; (S_u)_{u \notin T} \Big),
  $$
  where $T \in \binom{[2r_1 - 1]}{r_1}$ is the set of top $r_1$ blocks. For each integer $D \ge 1$, the number of possible records with $D_1 = D$ is bounded by:
  - at most $\binom{2r_1 - 1}{r_1} \le 4^{r_1}$ choices for $T$;
  - at most $\binom{r_1 \cdot B r_2}{D} \le (B R)^D$ choices for the $D$ missed edges in $\bigsqcup_{v \in T} E(H_v)$;
  - at most $\sum_{a=0}^{D-1} \binom{(r_1 - 1) B r_2^2}{a} \le \sum_{a=0}^{D-1} (B R^2)^a \le (B R^2)^D$ choices for $\bigsqcup_{u \notin T} S_u$ (using $\sum_{a=0}^{D-1} N^a = (N^D - 1)/(N - 1) \le N^D$ for all $N \ge 2$).

  Hence at most $4^{r_1} (B^2 R^3)^D \le \exp(r_1 \ln 4 + 3 D \ln(B R))$ distinct failure events occur with $D_1 = D$, each having probability at most $\exp(-m \cdot \frac{2 D}{(2B)^{r_1} r_2}) \le \exp(-2 D r_1 \ln 4 - 8 D \ln(B R) - 6 D)$. Summing over all $D \ge 1$,
  $$
  \Pr[\exists S \text{ in Case 1 covering } \mathcal{F}] \le \sum_{D=1}^{\infty} \exp\!\big((1 - 2D) r_1 \ln 4 - 5 D \ln(B R) - 6 D\big) \le \sum_{D=1}^{\infty} e^{-6 D} < 0.01.
  $$

- **Case 2 ($s_{r_1 + 1} > r_2 / 2$).**
  Here $x_v < 1/2$ for all $1 \le v \le r_1 + 1$, while $x_v \in [0, 1]$ for all $r_1 + 2 \le v \le 2r_1 - 1$ and $\sum x_v \ge r_1 - 1 + 1/r_2 > r_1 - 1$. By Lemma 2.2 with $\varepsilon = 0$, $e_{r_1}(x_1, \dots, x_{2r_1 - 1}) \ge 1/4$, and therefore $\Sigma(S) \ge \frac{1}{4 B^{r_1}}$. The total number of $(R - 1)$-subsets of $V$ satisfies (since $|V| \le 2 B r_1 r_2^2 = 2 B R r_2$ and $R - 1 \ge R / 2$)
  $$
  \binom{|V|}{R - 1} \le \left(\frac{e |V|}{R - 1}\right)^{R - 1} \le (4 e B r_2)^R = \exp\!\big(R \ln(4 e B r_2)\big).
  $$
  Meanwhile, since $r_1 \ge 2$ implies $2^{r_1} \ge 2 r_1$, and $B \ge 4, r_1 \ge 2, r_2 \ge 2$ imply $(B R)^2 / (4 e B r_2) = B r_1^2 r_2 / (4 e) \ge 32 / (4 e) > 2$, we have
  $$
  \frac{m}{4 B^{r_1}} \ge \frac{2^{r_1}}{4} r_2 \big(4 \ln(B R) + 3\big) \ge 2 R \ln(B R) + 3 r_2 > R \ln(4 e B r_2) + 6.
  $$
  Thus $\Pr[\exists S \text{ in Case 2 covering } \mathcal{F}] \le e^{-6} < 0.01$.

Combining both cases, $\Pr[\tau(\mathcal{F}) \le R - 1] < 0.02 < 1$, so there exists a realization $\mathcal{F}$ with $\tau(\mathcal{F}) = R$. Padding with $n - |V|$ isolated vertices gives an $n$-vertex critical $R$-uniform hypergraph. Finally, since $r_1 \ge 2, r_2 \ge 2, B \ge 4$ give $\ln(B R) \ge \ln 16 > 2.77$, we have $r_1 \ln 4 + 4 \ln(B R) + 3 \le 4 r_1 \ln(B R)$, so $m \le 5 (2 B)^{r_1} R \ln(B R)$ and $|\mathcal{F}| \le 4^{r_1} m \le 5 (8 B)^{r_1} R \ln(B R)$. $\square$

---

## 4. The Punctured-Plane Subsampling Lemma (Arbitrary Uniformity)

We now combine $\mathrm{PG}(2, 3) \setminus \{D_1\}$ with the two-level subsampling argument of Section 3 to handle arbitrary uniformities $r$.

**Lemma 4.1 (Weighted $\mathrm{PG}(2, 3)$ subsampling).**
*Let $B \ge 4$ be Kahn's constant, and suppose $r, n, k_0, k_1, m_0, m_1$ are positive integers satisfying:*
1. *$w_0 := k_0 m_0$ and $w_1 := k_1 m_1$ satisfy $3 w_0 + w_1 = r$ and $\frac{11}{10} w_0 \le w_1 \le \frac{6}{5} w_0$;*
2. *$k_0 \ge 20$, $k_1 \ge 20$, $m_0 \ge 3$, and $m_0 < m_1 \le \frac{4}{3} m_0$;*
3. *$9(2 k_0 - 1) B m_0^2 + 4(2 k_1 - 1) B m_1^2 \le n < B r^2$.*

*Putting $K_{\mathrm{sum}} := 3 k_0 + k_1$, we have*
$$
f(n, r) \le 60 \cdot (8 B)^{K_{\mathrm{sum}}} \cdot m_1 \cdot \big(2 K_{\mathrm{sum}} \ln 4 + 10 \ln(B r) + 10\big).
$$

*Proof.* Take the projective plane $\Pi = (I, \mathcal{L}_0) = \mathrm{PG}(2, 3)$ with omitted line $D_1$ and $12$ retained lines $\mathcal{L} = \mathcal{L}_0 \setminus \{D_1\}$. Assign parameters to each point $i \in I$:
- if $i \notin D_1$ ($9$ points): $(k_i, m_i, w_i) := (k_0, m_0, w_0)$;
- if $i \in D_1$ ($4$ points): $(k_i, m_i, w_i) := (k_1, m_1, w_1)$.

To each point $i \in I$, associate $2 k_i - 1$ pairwise disjoint blocks $V_{i, 1}, \dots, V_{i, 2k_i - 1}$, all pairwise disjoint across all $i \in I$, where each block $V_{i, v}$ carries a copy $H_{i, v}$ of Kahn's critical $m_i$-uniform hypergraph $H(m_i)$ ($|E(H_{i, v})| \le B m_i$, $|V_{i, v}| \le B m_i^2$, $\tau(H_{i, v}) = m_i$). Put $V_i := \bigsqcup_{v=1}^{2k_i - 1} V_{i, v}$ and $V := \bigsqcup_{i \in I} V_i$. By Hypothesis (3),
$$
|V| \le 9(2 k_0 - 1) B m_0^2 + 4(2 k_1 - 1) B m_1^2 \le n.
$$

Define the set of *outer tuples*
$$
\mathcal{T} := \left\{ \mathbf{e} = \big(L, (e_i)_{i \in L}\big) : L \in \mathcal{L},\; e_i \in \binom{[2 k_i - 1]}{k_i} \text{ for all } i \in L \right\}.
$$
Every retained line $L \in \mathcal{L}$ has $3$ points outside $D_1$ and $1$ point in $D_1$, so
$$
|\mathcal{T}| = 12 \binom{2 k_0 - 1}{k_0}^3 \binom{2 k_1 - 1}{k_1} \le 12 \cdot 4^{3 k_0 + k_1} = 12 \cdot 4^{K_{\mathrm{sum}}}.
$$
For each $\mathbf{e} = (L, (e_i)_{i \in L}) \in \mathcal{T}$, define the family of *candidate edges*
$$
\mathcal{H}_{\mathbf{e}} := \left\{ \bigcup_{i \in L} \bigcup_{v \in e_i} f_{i, v} : f_{i, v} \in E(H_{i, v}) \right\}.
$$
Every edge in $\mathcal{H}_{\mathbf{e}}$ has size $\sum_{i \in L} k_i m_i = 3 w_0 + w_1 = r$. Moreover, $\bigcup_{\mathbf{e} \in \mathcal{T}} \mathcal{H}_{\mathbf{e}}$ is intersecting: given $\mathbf{e} = (L, (e_i))$ and $\mathbf{e}' = (L', (e_i'))$, the lines $L, L'$ of $\mathrm{PG}(2, 3)$ share some point $i^* \in L \cap L'$; the $k_{i^*}$-subsets $e_{i^*}, e_{i^*}' \subseteq [2 k_{i^*} - 1]$ share some index $v^* \in e_{i^*} \cap e_{i^*}'$; and the local edges in $H_{i^*, v^*}$ intersect.

Set
$$
m := \left\lceil 4 \, m_1 (2 B)^{K_{\mathrm{sum}}} \cdot \big(2 K_{\mathrm{sum}} \ln 4 + 10 \ln(B r) + 10\big) \right\rceil.
$$
For each $\mathbf{e} \in \mathcal{T}$, draw $m$ independent uniform random edges (with replacement) from $\mathcal{H}_{\mathbf{e}}$, and let $\mathcal{F}$ be the set of distinct sampled edges. Then $\mathcal{F}$ is $r$-uniform, intersecting, lives on $|V| \le n$ vertices, and satisfies
$$
|\mathcal{F}| \le m |\mathcal{T}| \le 12 \cdot 4^{K_{\mathrm{sum}}} \cdot m \le 60 \cdot (8 B)^{K_{\mathrm{sum}}} \cdot m_1 \cdot \big(2 K_{\mathrm{sum}} \ln 4 + 10 \ln(B r) + 10\big).
$$
(Here $m \le 5 \, m_1 (2 B)^{K_{\mathrm{sum}}} (2 K_{\mathrm{sum}} \ln 4 + 10 \ln(B r) + 10)$ because the expression inside the ceiling exceeds $4$.)

It remains to show $\Pr[\tau(\mathcal{F}) \le r - 1] < 1$. Fix any $S \in \binom{V}{r - 1}$. For each $i \in I$ and $v \in [2 k_i - 1]$, define:
- $S_{i, v} := S \cap V_{i, v}$, $s_{i, v} := |S_{i, v}|$, $S_i := S \cap V_i$, $s_i := |S_i| = \sum_{v=1}^{2k_i - 1} s_{i, v}$;
- $M_{i, v}(S) := \{f \in E(H_{i, v}) : f \cap S_{i, v} = \emptyset\}$, $d_{i, v} := |M_{i, v}(S)|$, $p_{i, v} := d_{i, v} / |E(H_{i, v})|$;
- $x_{i, v} := (m_i - s_{i, v})_+ / m_i \in [0, 1]$ and $P_i(S) := \sum_{e_i \in \binom{[2k_i - 1]}{k_i}} \prod_{v \in e_i} p_{i, v}$.

By Lemma 2.4, $d_{i, v} \ge (m_i - s_{i, v})_+$ and $p_{i, v} \ge x_{i, v} / B$, so $P_i(S) \ge B^{-k_i} e_{k_i}(x_{i, 1}, \dots, x_{i, 2k_i - 1})$. By independence across all draws,
$$
\Pr[S \text{ covers } \mathcal{F}] = \prod_{\mathbf{e} \in \mathcal{T}} \big(1 - \Pr[\text{draw from } \mathbf{e} \text{ avoids } S]\big)^m \le \exp\!\big(-m \cdot \Sigma(S)\big),
$$
where
$$
\Sigma(S) := \sum_{\mathbf{e} \in \mathcal{T}} \Pr[\text{draw from } \mathbf{e} \text{ avoids } S] = \sum_{L \in \mathcal{L}} \prod_{i \in L} P_i(S).
$$

Define the set of *heavy points* of $\mathrm{PG}(2, 3)$:
$$
J_S := \left\{ i \in I : s_i > w_i - \frac{m_i}{2} \right\}.
$$

**Claim 4.2.** *$|J_S| \le 4$, $J_S \ne D_1$, and for every $i \in I \setminus J_S$ we have $P_i(S) \ge \frac{1}{2 B^{k_i}}$.*

*Proof of Claim 4.2.* For every $i \in J_S$, since $k_i \ge 20$, we have $m_i = w_i / k_i \le w_i / 20$, so $s_i > \frac{39}{40} w_i \ge \frac{39}{40} w_0$. If $|J_S| \ge 5$, then
$$
r - 1 = |S| \ge \sum_{i \in J_S} s_i > 5 \cdot \frac{39}{40} w_0 = \frac{39}{8} w_0 = 4.875 w_0,
$$
contradicting $r = 3 w_0 + w_1 \le (3 + \frac{6}{5}) w_0 = 4.2 w_0$. Thus $|J_S| \le 4$. Similarly, if $J_S = D_1$, then
$$
r - 1 \ge \sum_{i \in D_1} s_i > 4 \cdot \frac{39}{40} w_1 = 3.9 w_1,
$$
contradicting $r = 3 w_0 + w_1 \le (\frac{30}{11} + 1) w_1 = \frac{41}{11} w_1 < 3.73 w_1$. Thus $J_S \ne D_1$. Finally, for any $i \notin J_S$, $s_i \le w_i - m_i / 2$, so
$$
\sum_{v=1}^{2k_i - 1} x_{i, v} \ge (2 k_i - 1) - \frac{s_i}{m_i} \ge k_i - 1 + \frac{1}{2}.
$$
Lemma 2.1 with $\delta = 1/2$ yields $e_{k_i}(x_{i, 1}, \dots, x_{i, 2k_i - 1}) \ge 1/2$, whence $P_i(S) \ge \frac{1}{2 B^{k_i}}$. $\square$

We partition $\binom{V}{r - 1}$ into three classes:

- **Class 1 ($J_S \notin \mathcal{L}$).**
  Since $|J_S| \le 4$ and $J_S \ne D_1$, we have $J_S \notin \mathcal{L}_0$. By Lemma 2.3, there exists a retained line $L^* \in \mathcal{L}$ disjoint from $J_S$. By Claim 4.2,
  $$
  \Sigma(S) \ge \prod_{i \in L^*} P_i(S) \ge \prod_{i \in L^*} \frac{1}{2 B^{k_i}} = \frac{1}{16 \, B^{K_{\mathrm{sum}}}}.
  $$

- **Class 2 ($J_S = L_0 \in \mathcal{L}$, and there exists $i_0 \in L_0$ with $P_{i_0}(S) \ge \frac{1}{60 B^{k_{i_0}}}$).**
  In $\mathrm{PG}(2, 3)$, $i_0$ lies on $4$ lines; excluding $L_0$ and possibly $D_1$ leaves at least $2$ retained lines through $i_0$. Fix one such retained line $L^* \in \mathcal{L} \setminus \{L_0\}$. Since $L^* \cap L_0 = \{i_0\}$, all three points $j \in L^* \setminus \{i_0\}$ lie outside $J_S$, so Claim 4.2 gives
  $$
  \Sigma(S) \ge P_{i_0}(S) \prod_{j \in L^* \setminus \{i_0\}} P_j(S) \ge \frac{1}{60 B^{k_{i_0}}} \cdot \prod_{j \in L^* \setminus \{i_0\}} \frac{1}{2 B^{k_j}} = \frac{1}{480 \, B^{K_{\mathrm{sum}}}}.
  $$

**Union bound over Class 1 $\cup$ Class 2.** Every $S \in \text{Class 1} \cup \text{Class 2}$ has $\Sigma(S) \ge \frac{1}{480 B^{K_{\mathrm{sum}}}}$. Note that $K_{\mathrm{sum}} = 3 k_0 + k_1 \ge 80$ and $m_1 K_{\mathrm{sum}} = m_1(3 k_0 + k_1) \ge 3 m_0 k_0 + m_1 k_1 = r$, so $m_1 \ge r / K_{\mathrm{sum}}$. Therefore
$$
m \cdot \Sigma(S) \ge \frac{4 \, m_1 \cdot 2^{K_{\mathrm{sum}}} \cdot 10 \ln(B r)}{480} = \frac{2^{K_{\mathrm{sum}}}}{12} m_1 \ln(B r) \ge \frac{2^{K_{\mathrm{sum}}}}{12 \, K_{\mathrm{sum}}} r \ln(B r).
$$
Since $x \mapsto 2^x / (12 x)$ is strictly increasing for $x \ge 2$ and $2^{80} / (12 \cdot 80) > 10^{21}$, we get $m \cdot \Sigma(S) > 10^{21} r \ln(B r)$. Meanwhile, since $|V| \le n < B r^2$ and $r \ge 3 w_0 + w_1 \ge 240$ (as $k_i \ge 20, m_i \ge 3$), we have $r - 1 \ge r / 2$ and $2 e < B r$, so
$$
\binom{|V|}{r - 1} \le \left(\frac{e B r^2}{r / 2}\right)^r = (2 e B r)^r \le \exp\!\big(2 r \ln(B r)\big).
$$
Hence
$$
\Pr[\exists S \in \text{Class 1} \cup \text{Class 2 covering } \mathcal{F}] \le \exp\!\big((2 - 10^{21}) r \ln(B r)\big) < 0.01.
$$

- **Class 3 ($J_S = L_0 \in \mathcal{L}$, and $P_i(S) < \frac{1}{60 B^{k_i}}$ for every $i \in L_0$).**
  We first show that for every $i \in L_0$, ordering the sub-blocks of $V_i$ by decreasing intersection size $s_{i, 1} \ge s_{i, 2} \ge \dots \ge s_{i, 2k_i - 1}$ yields $s_{i, k_i + 1} \le m_i / 2$.

  Indeed, for each $i \in L_0$, if $w_i - s_i \ge m_i / 60$, then $\sum_{v=1}^{2k_i - 1} x_{i, v} \ge k_i - 1 + 1/60$, so Lemma 2.1 would give $e_{k_i}(x_i) \ge 1/60$ and hence $P_i(S) \ge \frac{1}{60 B^{k_i}}$, a contradiction. Thus $(w_i - s_i)_+ < m_i / 60 \le m_1 / 60$ for every $i \in L_0$. Using $(s_i - w_i)_+ - (w_i - s_i)_+ = s_i - w_i$, summing over the four points of $L_0$, and noting $\sum_{i \in L_0} s_i \le r - 1 < r = \sum_{i \in L_0} w_i$, we obtain
  $$
  \sum_{i \in L_0} (s_i - w_i)_+ < \sum_{i \in L_0} (w_i - s_i)_+ < 4 \cdot \frac{m_1}{60} = \frac{m_1}{15} \le \frac{4}{45} m_0 < \frac{m_0}{10} \le \frac{m_i}{10}
  $$
  for every $i \in L_0$. Consequently, for every $i \in L_0$, $s_i < w_i + m_i / 10$, which implies
  $$
  \sum_{v=1}^{2k_i - 1} x_{i, v} \ge (2 k_i - 1) - \frac{s_i}{m_i} > k_i - 1 - \frac{1}{10}.
  $$
  If $s_{i, k_i + 1} > m_i / 2$, then $x_{i, 1}, \dots, x_{i, k_i + 1} < 1/2$, so Lemma 2.2 (with $\varepsilon = 1/10$) would yield $e_{k_i}(x_i) \ge 1/5$, giving $P_i(S) \ge \frac{1}{5 B^{k_i}} > \frac{1}{60 B^{k_i}}$, a contradiction. Therefore $s_{i, k_i + 1} \le m_i / 2$ for every $i \in L_0$.

  Now fix, for each $i \in L_0$, the set $T_i \in \binom{[2 k_i - 1]}{k_i}$ of the $k_i$ sub-blocks of $V_i$ with largest intersection sizes $s_{i, v}$. For every $u \in [2 k_i - 1] \setminus T_i$, we have $s_{i, u} \le m_i / 2$, so Lemma 2.4 gives $p_{i, u} \ge 1 / (2 B)$. Summing over the $k_i$ distinct edges $e_{i, v} := \{v\} \cup ([2 k_i - 1] \setminus T_i)$ for $v \in T_i$, we obtain
  $$
  P_i(S) \ge \sum_{v \in T_i} p_{i, v} \left(\frac{1}{2 B}\right)^{k_i - 1} \ge \frac{2 D_i}{(2 B)^{k_i} m_i}, \qquad D_i := \sum_{v \in T_i} d_{i, v}.
  $$
  For each of the four points $i \in L_0$, pick one retained line $L_i^* \in \mathcal{L} \setminus \{L_0\}$ through $i$. The four lines $\{L_i^* : i \in L_0\}$ are pairwise distinct: if $L_{i_1}^* = L_{i_2}^*$ for distinct $i_1, i_2 \in L_0$, then that common line would contain two points of $L_0$ and hence equal $L_0$, a contradiction. On each $L_i^*$, all three points $j \in L_i^* \setminus \{i\}$ lie outside $L_0 = J_S$, so Claim 4.2 gives $P_j(S) \ge \frac{1}{2 B^{k_j}}$. Multiplying and summing over the four distinct retained lines $L_i^*$,
  $$
  \Sigma(S) \ge \sum_{i \in L_0} \prod_{j \in L_i^*} P_j(S) \ge \sum_{i \in L_0} \frac{2 D_i}{8 \, m_i (2 B)^{k_i} \prod_{j \in L_i^* \setminus \{i\}} B^{k_j}} \ge \frac{D_{\mathrm{tot}}}{4 \, m_1 (2 B)^{K_{\mathrm{sum}}}},
  $$
  where $D_{\mathrm{tot}} := \sum_{i \in L_0} D_i$.

  Let $a_i := \sum_{u \notin T_i} s_{i, u}$ for $i \in L_0$, $E_{\mathrm{out}} := \sum_{j \notin L_0} s_j$, and $A_{\mathrm{tot}} := E_{\mathrm{out}} + \sum_{i \in L_0} a_i$. For each $i \in L_0$, Lemma 2.4 gives
  $$
  D_i = \sum_{v \in T_i} d_{i, v} \ge \sum_{v \in T_i} (m_i - s_{i, v}) = k_i m_i - (s_i - a_i) = w_i - s_i + a_i.
  $$
  Summing over $i \in L_0$ and using $\sum_{i \in L_0} w_i = r$ and $\sum_{i \in L_0} s_i = r - 1 - E_{\mathrm{out}}$, we get
  $$
  D_{\mathrm{tot}} \ge r - (r - 1 - E_{\mathrm{out}}) + \sum_{i \in L_0} a_i = 1 + A_{\mathrm{tot}}.
  $$
  In particular, $D_{\mathrm{tot}} \ge 1$ and $A_{\mathrm{tot}} \le D_{\mathrm{tot}} - 1$.

  Finally, define the record
  $$
  \Phi(S) := \Big( L_0,\; (T_i)_{i \in L_0},\; (M_{i, v}(S))_{i \in L_0, v \in T_i},\; S_{\mathrm{rem}} \Big),
  $$
  where $S_{\mathrm{rem}} := \left(\bigcup_{j \notin L_0} S_j\right) \cup \left(\bigcup_{i \in L_0} \bigcup_{u \notin T_i} S_{i, u}\right)$ has size $|S_{\mathrm{rem}}| = A_{\mathrm{tot}} \le D_{\mathrm{tot}} - 1$. Because $S_{\mathrm{rem}}$ determines $M_{j, v}(S)$ for all $j \notin L_0$ and all $i \in L_0, u \notin T_i$, while $(M_{i, v}(S))_{i \in L_0, v \in T_i}$ is explicitly recorded, $\Phi(S)$ completely determines the set of edges in $\bigcup_{\mathbf{e} \in \mathcal{T}} \mathcal{H}_{\mathbf{e}}$ disjoint from $S$, and thus completely determines the failure event $\{S \text{ covers } \mathcal{F}\}$.

  For each integer $D \ge 1$, the number of possible records with $D_{\mathrm{tot}} = D$ is at most:
  - $12$ choices for $L_0 \in \mathcal{L}$;
  - $\prod_{i \in L_0} \binom{2k_i - 1}{k_i} \le 4^{K_{\mathrm{sum}}}$ choices for $(T_i)_{i \in L_0}$;
  - at most $\binom{B r}{D} \le (B r)^D$ choices for the $D$ missed edges from $\bigsqcup_{i \in L_0, v \in T_i} E(H_{i, v})$, whose total size is $\sum_{i \in L_0} k_i |E(H_{i, v})| \le B \sum_{i \in L_0} w_i = B r$;
  - at most $\sum_{A=0}^{D-1} \binom{|V|}{A} \le \sum_{A=0}^{D-1} n^A \le n^D \le (B r^2)^D$ choices for $S_{\mathrm{rem}}$.

  Thus there are at most $12 \cdot 4^{K_{\mathrm{sum}}} (B^2 r^3)^D \le 12 \exp(K_{\mathrm{sum}} \ln 4 + 3 D \ln(B r))$ distinct failure events in Class 3 with $D_{\mathrm{tot}} = D$, each having probability at most
  $$
  \exp\!\left(-m \cdot \frac{D}{4 \, m_1 (2 B)^{K_{\mathrm{sum}}}}\right) \le \exp\!\big(-D (2 K_{\mathrm{sum}} \ln 4 + 10 \ln(B r) + 10)\big).
  $$
  Summing over all $D \ge 1$,
  $$
  \Pr[\exists S \in \text{Class 3 covering } \mathcal{F}] \le 12 \sum_{D=1}^{\infty} \exp\!\big((1 - 2D) K_{\mathrm{sum}} \ln 4 - 7 D \ln(B r) - 10 D\big) < 12 \sum_{D=1}^{\infty} e^{-10 D} < 0.001.
  $$

Combining all three classes, $\Pr[\tau(\mathcal{F}) \le r - 1] < 0.01 + 0.001 < 1$. Therefore a realization $\mathcal{F}$ with $\tau(\mathcal{F}) = r$ exists. Padding with $n - |V|$ isolated vertices completes the proof. $\square$

---

## 5. Proof of Theorems 1 and 2

### 5.1. Proof of Theorem 1

Part (1) is immediate: for $n \ge B r^2$, Kahn's critical $r$-uniform hypergraph $H(r)$ has $|V(H(r))| \le B r^2 \le n$ and $|E(H(r))| \le B r$, so padding with isolated vertices gives $f(n, r) \le B r$.

For Part (2), fix $r \ge 10^5$ and $2 r - 1 \le n < B r^2$. First note that whenever $3 w_0 + w_1 = r$, the ratio condition $\frac{11}{10} w_0 \le w_1 \le \frac{6}{5} w_0$ is equivalent to
$$
\frac{11}{41} r \le w_1 \le \frac{2}{7} r, \qquad \text{which implies} \qquad \frac{5}{21} r \le w_0 \le \frac{10}{41} r.
$$
The closed interval $I_r := \left[\frac{11}{41} r, \frac{2}{7} r\right]$ has length $\frac{5}{287} r$. For any positive integers $a, b$ with $\gcd(3 a, b) = 1$, the Chinese Remainder Theorem implies that the congruence system $w_1 \equiv 0 \pmod b$ and $w_1 \equiv r \pmod{3 a}$ defines a unique residue class modulo $3 a b$. Hence whenever $3 a b \le \frac{5}{287} r$, there exists an integer $w_1 \in I_r$ divisible by $b$ with $r - w_1$ divisible by $3 a$, yielding positive integers $x = (r - w_1)/(3 a)$ and $y = w_1 / b$ such that $3(a x) + (b y) = r$ and $\frac{11}{10} (a x) \le b y \le \frac{6}{5} (a x)$.

Whenever Lemma 4.1 applies with $m_1 \le \frac{n}{6 B r}$, we can simplify its upper bound: since $m_1 \le \frac{4}{3} m_0$, we have $m_1 K_{\mathrm{sum}} = m_1(3 k_0 + k_1) \le 4 w_0 + w_1 \le \frac{4}{3} r$, so $2 \ln 4 \cdot m_1 K_{\mathrm{sum}} \le \frac{8 \ln 4}{3} r < 4 r$; and since $B \ge 4$ and $r \ge 10^5$ give $\ln(B r) > 12$, we have $10 \ln(B r) + 10 < 11 \ln(B r)$, so $m_1(10 \ln(B r) + 10) \le \frac{11}{6 B} \frac{n}{r} \ln(B r) < \frac{n}{2 r} \ln(B r)$. Hence Lemma 4.1 gives
$$
f(n, r) \le 60 \cdot (8 B)^{K_{\mathrm{sum}}} \cdot \left(4 r + \frac{n}{2 r} \ln(B r)\right) \le 240 \cdot (8 B)^{K_{\mathrm{sum}}} \cdot \left(r + \frac{n}{r} \ln(B r)\right). \tag{$\star$}
$$

We now partition $2 r - 1 \le n < B r^2$ into four exhaustive regimes:

- **Regime A ($2r - 1 \le n < 24 B r$).**
  Padding $K_{2r - 1}^{(r)}$ with $n - (2r - 1)$ isolated vertices gives
  $$
  f(n, r) \le \binom{2 r - 1}{r} < 4^r = 2^{2 r} < 2^{48 B r^2 / n} < 240 \cdot (8 B)^{1872 B r^2 / n} \cdot \left(r + \frac{n}{r} \ln(B r)\right).
  $$

- **Regime B ($24 B r \le n \le \frac{8 B}{17} r^{3/2}$).**
  Let $N_0 := \lfloor n / (8 B r) \rfloor \ge 3$. Set $m_0 := N_0 - 1$ if $N_0 \equiv 2 \pmod 3$, and $m_0 := N_0$ otherwise; put $m_1 := m_0 + 1$. Then $m_0 \ge 3$ (if $N_0 \equiv 2 \pmod 3$ then $N_0 \ge 5$, so $m_0 \ge 4$), $\gcd(3 m_0, m_1) = 1$, $m_0 < m_1 \le \frac{4}{3} m_0$, and
  $$
  \frac{n}{24 B r} \le \frac{n}{8 B r} - 2 \le m_0 \le \frac{n}{8 B r} \le \frac{\sqrt{r}}{17}.
  $$
  (Here $\frac{n}{8 B r} - 2 \ge \frac{1}{3} \frac{n}{8 B r}$ since $\frac{n}{8 B r} \ge 3$.) Thus $3 m_0 m_1 \le 4 m_0^2 \le \frac{4}{289} r < \frac{5}{287} r$, so CRT gives positive integers $k_0, k_1$ with $w_0 = k_0 m_0$, $w_1 = k_1 m_1$, $3 w_0 + w_1 = r$, and $\frac{11}{10} w_0 \le w_1 \le \frac{6}{5} w_0$. Check the hypotheses of Lemma 4.1:
  - $k_0 = w_0 / m_0 \ge \frac{5}{21} \cdot 17 \sqrt{r} > 4 \sqrt{r} > 20$ and $k_1 = w_1 / m_1 \ge \frac{11}{41} \cdot \frac{3}{4} \cdot 17 \sqrt{r} > 3 \sqrt{r} > 20$;
  - $9(2k_0 - 1) B m_0^2 + 4(2k_1 - 1) B m_1^2 < 18 B w_0 m_0 + 8 B w_1 m_1 \le \left(18 \cdot \frac{10}{41} + 8 \cdot \frac{2}{7} \cdot \frac{4}{3}\right) B r m_0 < 8 B r m_0 \le n$;
  - $m_1 \le \frac{4}{3} m_0 \le \frac{n}{6 B r}$;
  - $K_{\mathrm{sum}} = 3 k_0 + k_1 = 3 \frac{w_0}{m_0} + \frac{w_1}{m_1} < \frac{3 w_0 + w_1}{m_0} = \frac{r}{m_0} \le \frac{24 B r^2}{n}$.

  Thus ($\star$) yields $f(n, r) \le 240 \cdot (8 B)^{24 B r^2 / n} \cdot (r + \frac{n}{r} \ln(B r))$.

- **Regime C ($\frac{8 B}{17} r^{3/2} < n < 32 B r^{3/2}$).**
  Set $n' := \lfloor \frac{8 B}{17} r^{3/2} \rfloor$. Since $r \ge 10^5$, we have $\frac{8}{17} \sqrt{r} > 148 > 25$, so $n' \ge 24 B r$ and $n' \ge \frac{7 B}{17} r^{3/2}$. Hence $n'$ lies in Regime B, and $\frac{n}{n'} < \frac{32 \cdot 17}{7} < 78$. By monotonicity $f(n, r) \le f(n', r)$ (padding with $n - n'$ isolated vertices) and $n' < n$, Regime B gives
  $$
  f(n, r) \le 240 \cdot (8 B)^{24 B r^2 / n'} \cdot \left(r + \frac{n'}{r} \ln(B r)\right) \le 240 \cdot (8 B)^{1872 B r^2 / n} \cdot \left(r + \frac{n}{r} \ln(B r)\right).
  $$

- **Regime D ($32 B r^{3/2} \le n < B r^2$).**
  Set $K := \max\{20, \lceil 2 B r^2 / n \rceil\}$. Choose $k_0 := K + 1$ if $K \equiv 2 \pmod 3$, and $k_0 := K$ otherwise; put $k_1 := k_0 + 1$. Then $k_0 \ge 20$, $\gcd(3 k_0, k_1) = 1$, and $k_0 \le \max\{21, \frac{2 B r^2}{n} + 2\} \le \max\{21, \frac{\sqrt{r}}{16} + 2\} \le \frac{\sqrt{r}}{14}$ (using $\sqrt{r} \ge \sqrt{10^5} > 316$). Since $k_1 \le \frac{21}{20} k_0$, we have $3 k_0 k_1 \le \frac{63}{20} k_0^2 \le \frac{63}{20 \cdot 196} r < \frac{5}{287} r$, so CRT gives positive integers $m_0, m_1$ with $w_0 = k_0 m_0$, $w_1 = k_1 m_1$, $3 w_0 + w_1 = r$, and $\frac{11}{10} w_0 \le w_1 \le \frac{6}{5} w_0$. Check the hypotheses of Lemma 4.1:
  - $m_0 = w_0 / k_0 \ge \frac{5}{21} \cdot 14 \sqrt{r} > 1000 \ge 3$;
  - $m_1 = \frac{w_1}{k_1} \ge \frac{11}{10} \cdot \frac{k_0}{k_0 + 1} m_0 \ge \frac{22}{21} m_0 > m_0$ and $m_1 < \frac{6}{5} m_0 < \frac{4}{3} m_0$;
  - $9(2k_0 - 1) B m_0^2 + 4(2k_1 - 1) B m_1^2 < 18 B \frac{w_0^2}{k_0} + 8 B \frac{w_1^2}{k_1} \le \left(18 (\frac{10}{41})^2 + 8 (\frac{2}{7})^2\right) \frac{B r^2}{k_0} < \frac{2 B r^2}{k_0} \le n$;
  - $m_1 = \frac{w_1}{k_1} < \frac{(2/7) r}{2 B r^2 / n} = \frac{n}{7 B r} < \frac{n}{6 B r}$;
  - Since $n < B r^2$ implies $B r^2 / n > 1$, we have $K_{\mathrm{sum}} = 4 k_0 + 1 \le 4(21 + \frac{2 B r^2}{n}) + 1 = 85 + \frac{8 B r^2}{n} < \frac{93 B r^2}{n}$.

  Thus ($\star$) yields $f(n, r) \le 240 \cdot (8 B)^{93 B r^2 / n} \cdot (r + \frac{n}{r} \ln(B r))$.

In all four regimes, Theorem 1(2) holds. $\square$

### 5.2. Proof of Theorem 2

**Lower bound (completely self-contained, all $r \ge 2$ and $n \ge 2r - 1$).**
First, for every critical $r$-uniform hypergraph $H$ with $r \ge 2$: fix an edge $e \in E(H)$. For each $v \in e$, the $(r-1)$-set $e \setminus \{v\}$ is not a cover, so there exists an edge $f_v \in E(H)$ disjoint from $e \setminus \{v\}$; since $H$ is intersecting, $f_v \cap e = \{v\}$. Hence the $r$ edges $f_v$ ($v \in e$) are distinct from one another and from $e$, giving $f(n, r) \ge r + 1$ and $\log_2 f(n, r) \ge \log_2 r$.

Second, every $(r-1)$-subset of $[n]$ misses at least one edge of $H$, while each edge misses $\binom{n - r}{r - 1}$ subsets of size $r - 1$. Hence
$$
f(n, r) \ge \frac{\binom{n}{r - 1}}{\binom{n - r}{r - 1}} = \prod_{i=0}^{r - 2} \frac{n - i}{n - r - i} = \prod_{i=0}^{r - 2} \left(1 + \frac{r}{n - r - i}\right).
$$
- If $n = 2 r - 1$, every factor satisfies $\frac{2r - 1 - i}{r - 1 - i} > 2$, so $f(2r-1, r) > 2^{r - 1} \ge 2^{r / 2} \ge 2^{r^2 / (2(2r-1))}$.
- If $n \ge 2 r$, then $0 < \frac{r}{n} \le \frac{1}{2}$ and $n - r - i < n$ for every $i \ge 0$. By convexity of $t \mapsto 2^t$ on $[0, 1]$, we have $1 + t \ge 2^t$ for all $t \in [0, 1]$, so
  $$
  f(n, r) \ge \left(1 + \frac{r}{n}\right)^{r - 1} \ge 2^{\frac{r(r - 1)}{n}} \ge 2^{\frac{r^2}{2 n}}.
  $$
Combining the two bounds yields $\log_2 f(n, r) \ge \max\!\left\{\frac{r^2}{2n}, \log_2 r\right\} \ge \frac{1}{4}\!\left(\frac{r^2}{n} + \log_2 r\right)$.

**Upper bound.**
- If $n \ge B r^2$: Theorem 1(1) gives $\log_2 f(n, r) \le \log_2(B r) \le (1 + \log_2 B) \log_2 r$.
- If $2 \le r < 10^5$ and $2r - 1 \le n < B r^2$: padding $K_{2r-1}^{(r)}$ gives $\log_2 f(n, r) \le \log_2 \binom{2r-1}{r} < 2 r < 2 \cdot 10^5 \log_2 r$.
- If $r \ge 10^5$ and $2r - 1 \le n < B r^2$: Theorem 1(2) gives, using $r + \frac{n}{r}\ln(B r) \le (1 + B \ln(B r)) r \le B^2 r^2$,
  $$
  \log_2 f(n, r) \le \log_2 240 + 1872 B \log_2(8 B) \cdot \frac{r^2}{n} + 2 \log_2(B r) \le c_2 \left(\frac{r^2}{n} + \log_2 r\right)
  $$
  for an absolute constant $c_2 = c_2(B)$.

The two immediate consequences follow directly:
1. For $2r - 1 \le n \le r^2 / \log_2 r$, we have $\log_2 r \le r^2 / n$; combined with $\log_2 f(n, r) \ge \frac{r^2}{2n}$ proved above and the upper bound of Theorem 2, this gives $\frac{1}{2} \frac{r^2}{n} \le \log_2 f(n, r) \le 2 c_2 \frac{r^2}{n}$, i.e., $f(n, r) = 2^{\Theta(r^2 / n)}$.
2. For fixed $c > 0$, take $r \ge \max(10^5, 2/c)$ and set $n = \lfloor c r^2 \rfloor \ge 2r - 1$. If $n \ge B r^2$, Theorem 1(1) gives $f(n, r) \le B r = O_c(r \log r)$. If $n < B r^2$, then $c r^2 \ge 2 r > 2$ implies $n > \frac{1}{2} c r^2$, so $r^2 / n < 2 / c$ and $r + \frac{n}{r}\ln(B r) = O_c(r \log r)$, whence Theorem 1(2) gives $f(\lfloor c r^2 \rfloor, r) = O_c(r \log r)$. $\square$

---

## 6. Computational Verification and Controls

The proof of Theorems 1–2 and Proposition 3 is entirely by hand (modulo Kahn's theorem [Ka94]). Two independent Python scripts (`verify_primary.py` and `verify_independent.py`, executed by `run_all.sh`) independently audit every combinatorial building block, rational constant, and finite hypothesis, including negative controls that must fail for the expected reason:

1. **$\mathrm{PG}(2, 3) \setminus \{D_1\}$ (Lemma 2.3):** Verified exhaustively over all subsets of size $\le 4$ by two separate constructions — projective vector space $\mathbb{F}_3^3 \setminus \{0\} / \mathbb{F}_3^*$ (`verify_primary.py`) and cyclic Singer difference set $\{0, 1, 3, 9\} \pmod{13}$ (`verify_independent.py`). Both confirm that the blockers of size $\le 4$ are precisely the $13$ lines and that any four retained lines chosen through the four points of a retained line $L_0$ are pairwise distinct. *Negative control:* omitting two lines $D_1, D_2$ yields $6$ non-line $4$-blockers.
2. **Elementary symmetric bounds (Lemmas 2.1–2.2):** Verified over all extreme boundary points in both floating-point (`k = 2..12`) and exact rational arithmetic (`fractions.Fraction`, `k = 2..14`), plus random interior sampling, confirming sharp minima $1/4$ ($\varepsilon = 0$), $1/5$ ($\varepsilon = 1/10$), and $1/8$ ($\varepsilon = 1/4$), and verifying the inductive ratios for $a_d$ and $b_d$ through $d = 49$. *Negative controls:* $\varepsilon = 0.5$ gives $e_2 = 0 < 1/8$; $\varepsilon = 3/8$ gives exact $e_2 = 1/16 < 1/8$.
3. **Concrete small wreath subsampling:** Built full wreath products $K_3 \rtimes K_3$ ($27$ edges, $R = 4, n = 9$), $K_3 \rtimes (\mathrm{Fano} - 1)$ ($108$ edges, $R = 6, n = 21$), and $K_5^{(3)} \rtimes K_3$ ($270$ edges, $R = 6, n = 15$) and extracted strictly smaller critical subfamilies ($14$, $39$, and $67$ edges, respectively) verified by exact hitting-set recursion. *Negative control:* deleting one edge from each minimal critical subsample drops $\tau \le R - 1$.
4. **Regime, CRT, and exact rational constant audit:** Checked every arithmetic inequality in exact `fractions.Fraction` arithmetic, audited CRT weight existence and vertex/probability margins across $540$ instances of $(B, r, n)$ up to $r = 10^{12} + 39$ (including primes and exact regime boundaries), and verified the lower bound $\binom{n}{r-1}/\binom{n-r}{r-1} \ge 2^{r^2/(2n)}$ over $4{,}402$ pairs $(n, r)$ (exact integers for $r \le 25$ and $n \le 120$), with a negative control showing $2^{2r^2/n}$ fails at $(100, 10)$.

---

## 7. Limits, Scope, and Credits

- **Relation to Erdős Problem #21:** The original question of Erdős Problem #21 ($g(r) = O(r)$ for unconstrained $n$) was solved by Kahn [Ka94]. Nothing in this note changes $g(r)$, the lower bound on $g(r)$, or the best constant in $g(r) \le B r$.
- **External input:** Our proof uses Kahn's linear upper bound $g(m) \le B m$ [Ka94] as a black box (in the exact form quoted as Theorem 6 in [BJS26]). Because $B$ is not explicit in [Ka94], our constant $c_2$ in Theorem 2 depends on $B$, though Theorem 1 makes the dependence on $B$ completely explicit for all $r \ge 10^5$.
- **Remaining open problems:** Our result closes the logarithmic gap in the *exponent* of $f(n, r)$ for all $n \ge 2r - 1$, leaving open (i) the exact constant in the exponent $\lim \frac{n}{r^2} \log_2 f(n, r)$ when $r \ll n \ll r^2 / \log r$, (ii) whether $f(\lfloor c r^2 \rfloor, r) = O_c(r)$ (removing the single $\log r$ factor near the quadratic threshold), and (iii) the question in [BJS26] of separating $f(n, r)$ from the non-intersecting Turán/covering function $U(n, n - r + 1, r)$ beyond constant factors.
- **Borrowed ideas credited:** The space-constrained function $f(n, r)$ is due to Alon, Bucić, Christoph, and Krivelevich [ABCK24]; the wreath-product interpolation framework is due to Bucić, Jain, and Sivashankar [BJS26] (with the double-counting lower bound (1) attributed there to de Caen); the ideas of omitting lines from a projective plane to adjust edge weights and recording missed local edge-sets to compress the union bound over structured $(r-1)$-sets are inspired by Wang, Wang, and Yue [WWY26].

## References

- [ABCK24] N. Alon, M. Bucić, M. Christoph, and M. Krivelevich, *The power of many colours*, Forum Math. Sigma 12 (2024), Paper No. e118.
- [BJS26] M. Bucić, V. Jain, and V. Sivashankar, *Intersecting hypergraphs with large cover number*, Combinatorial Theory 6 (2026), no. 3, Paper No. 1 (arXiv:2503.14918, opened and read in full).
- [ErLo75] P. Erdős and L. Lovász, *Problems and results on 3-chromatic hypergraphs and some related questions*, Colloq. Math. Soc. János Bolyai 10 (1975), 609–627 (cited via [BJS26] and [Si26]).
- [Ka92b] J. Kahn, *On a problem of Erdős and Lovász: random lines in a projective plane*, Combinatorica 12 (1992), 417–423 (cited via [BJS26]).
- [Ka94] J. Kahn, *On a problem of Erdős and Lovász. II. $n(r) = O(r)$*, J. Amer. Math. Soc. 7 (1994), 125–143 (cited via Theorem 6 of [BJS26]).
- [Os26] M. Osman, *The Erdős–Lovász cover number problem: $g(6) = 17$, and new lower bounds for every $r$*, Zenodo, doi:10.5281/zenodo.23269241 (October 2026, abstract read via DataCite).
- [Si26] V. Sivashankar, *An improved lower bound for the Erdős–Lovász cover number problem*, arXiv:2606.24878v2 (July 2026, opened and read in full).
- [WWY26] G. Wang, L. Wang, and J. Yue, *The Duke–Erdős problem on intersecting hypergraphs: a sharp asymptotic solution*, arXiv:2611.01915v2 (December 2026, opened and read in full).
