# Research Notes — Erdős Problem #21 (Space-Constrained Erdős–Lovász Problem)

## 1. Screening of Target List (Why #21 was chosen)

Target list in order of preference: #107, #604, #21, #707.
- **#107 ($500, Happy Ending):** Heavy late-December 2026 activity: Hu–Shao–Shen (`arXiv:2612.37321`, Dec 22) proved $\mathrm{ES}(n) \le 2^{n + O(\log n)}$; Grenfell–Klopp–Askey et al. posted ~10 Hexagon preprints Dec 25–27 (`2612.09518` $\mathrm{ES}(7) \le 56$, `2612.08903` Erdős–Tuza–Valtr up to a polynomial factor, `2612.08913` halving fails, `2612.08922` thinning/packing cups and caps); Kominers (`2612.08602`, Dec 26) proved Baek's conjecture; three existing submissions (`wcyme7`, `bfwk69`, `am1fly`). Set aside as overcrowded for lightweight work.
- **#604 ($500, pinned distances):** Weak conjecture solved by OpenAI (Sept 2026); Zou (`2612.05905`, Dec 22) proved polylogarithmic loss; Price (`2612.03581`, Dec 18) and Goel (`2612.04101`) treated distinct distances; Wu–Peng (`2612.00264`, `2612.00258`) treated rational general position and convex analytic ovals; four existing submissions (`h4zaos`, `bs82cv`, `2j4j9t`, `utt59f`). Set aside as heavily crowded.
- **#707 ($1000, Sidon sets in perfect difference sets):** Disproved by Hall (1947) and Alexeev–Mixon (`arXiv:2510.19804`). Size-3 embeddability proved by Will Sawin (MathOverflow 501983, Oct 2025) and size-4 non-embeddability into Singer/Desarguesian PDSs proved by Peter Mueller (MathOverflow 501983, causing withdrawal of Tong Niu `arXiv:2604.25214`). Unconditional size-4 non-embeddability across non-Desarguesian cyclic planes appears blocked by the Prime Power / Desarguesian Conjecture (only $\{1,2,4,8\}$ puts 3 Baer-absolute points on a line, and it embeds in $q=8$).
- **#21 ($500, Erdős–Lovász intersecting families with maximal cover number):** `mm.py 21` reports `open for partials | counted partials: 1 | set aside: 0`. Original question ($g(r) = O(r)$) solved by Kahn (1994). Only one counted partial (`g3gm2k`, Dec 27, 2026, on Barát's 2-intersecting Problem 2.1) and one exposition (`bsh3e8`, small values $f(1),\dots,f(5)$). No prior submission by Daniel Seijo in `sent.jsonl`.

## 2. Section 1 Prior-Art Queries (Problem #21)

- `python3 ops/mm.py 21`: `21 | open for partials | counted partials: 1 | set aside: 0`.
- `python3 ops/status.py 21`: `21 | status: solved | claim: proved | updated 2026-10-08 | claims 1: 1994_01_01_kahn`.
- `COUNTED.md` line for 21: `g3gm2k` (2026-12-27, VERIFIED — answers Barát Problem 2.1 for 2-intersecting families with $\tau = r - 1$, proves $|E| \ge \binom{r}{2} + 1$ with equality iff biplane, constructs exponential-size family $< \binom{2r-2}{r}$ for all $r \ge 4$) and `bsh3e8` (2026-11-27, EXPOSITION — small values $f(1),\dots,f(5)$).
- `erdosproblemaday.com/report/21`: Not found. `erdosproblemaday.com/problem/21` and `FormalConjectures/ErdosProblems/21.lean`: state $f(n)$ (here denoted $g(r)$), Kahn (1994), Erdős–Lovász $\frac{8}{3}n - 3$, Tripathi ($f(3)=6, f(4)=9$), Barát–Wanless ($f(5)=13$), and Sivashankar (`arXiv:2606.24878v2`).
- `python3 ops/ghtree.py 21`: hits in `grandchallenge/MATH-PROGRAMME`, `lefttosolve2/open-math-agents` (small values / lower / three_n reductions), `rjwalters/lean-genius`, `plby/lean-proofs` (Lean port of Kahn's theorem).
- `grep -i ... ops/nistal.txt`: no matches on Problem #21 (only Borg cross-intersecting and spectral rank problem 21).
- `python3 -I ops/hexagrep.py 'intersecting.*famil|Erdős–Lovász|Erdos-Lovasz|blocking.*set|covering number'`: no hits on space-constrained Erdős–Lovász $f(n, r)$ (mostly covering numbers $C(v,k,t)$ and Mills numbers).
- `gh search repos erdos 21` & `gh search code Erdos21`: found `alpalbayrak91-boop/erdos21-573-palomar` (Erdős–Lovász $8r/3 - 3$ bound in Lean), `Inaccessible-Aleph/erdos-21-proofs` ($8r/3 - 3$, $f(3)=6$, $f(4)=9$ in Lean), `ToskElCalcetin/erdos-lean` (`g3gm2k`, 2-intersecting).
- `python3 -I ops/prior.py 'Erdős Problem 21' 'Erdős-Lovász intersecting covering number' 'Erdos-Lovasz cover number'` and `python3 -I ops/ztitle.py 21`: uncovered Mohamed Osman (`10.5281/zenodo.23269241`, Oct 2026, proving $g(6) = 17$, $g(r) \ge 3r - 3$ answering Sivashankar's $+4 \to +3$ remark, $g(r) \ge 3r - 2$ for $r \ge 16$, and $\liminf g(r)/r \ge 3.1108$).
- Papers downloaded and read in full via `ops/axget.py`:
  - `arXiv:2606.24878v2` (Sivashankar, July 2026): $g(r) \ge 3r - 4$ and $\ge ((41-\sqrt{19})/12 - o(1)) r$.
  - `arXiv:2011.04444` (Barát, Nov 2020 / J. Combin. Des. 2021): $g(5) = 13$, $m(3..6)$ in $\mathrm{PG}(2, r-1)$, 2-intersecting Problem 2.1.
  - `arXiv:1409.4610` (Tripathi, Sept 2014): $g(3) = 6$, $g(4) = 9$.
  - `arXiv:2611.01915v2` (Wang–Wang–Yue, Dec 20, 2026): Duke–Erdős problem $m(k, b) = (1+o(1)) kb$ for $\sqrt{k}\log k \ll b \le k^A$; introduces omitted-line projective-plane weighting and missed-edge record counting.
  - `arXiv:2503.14918` (Bucić–Jain–Sivashankar, April 2025 / *Combinatorial Theory* 2026): space-constrained $f(n, r) = 2^{\tilde{\Theta}(r^2/n)}$ via upper bound $(n/r)^{O(r^2/n)}$, leaving a $\log(n/r)$ gap in the exponent.
  - `arXiv:2410.23723v3` (Yan–Peng, Nov 2024): full difference sets $\mathcal{D}(\mathcal{F})$ (tangential to #21).

## 3. Section 4 Prior-Art Re-Checks (Exact Result & Author Surnames)

All repeated after finding the exact theorem $\log_2 f(n, r) = \Theta(r^2 / n + \log_2 r)$ and $f(n, r) = 2^{\Theta(r^2 / n)}$ for $2r - 1 \le n \le r^2 / \log_2 r$:
- `python3 -I ops/prior.py 'Intersecting hypergraphs with large cover number' '2503.14918' 'Bucic Jain Sivashankar' 'Erdos-Lovasz n vertices'`:
  - DataCite: only `arXiv:2503.14918` itself, older Ryser papers (`0709.3138`, `1409.4938`, `1609.05458`), and unrelated multipartite/Ryser Zenodo preprints (`10.5281/zenodo.23180258` Yiming Liu on $r$-partite $t$-intersecting hypergraphs with $r = 3t$; `10.5281/zenodo.25184606` Pullagurla on linear Ryser).
  - OpenAlex: `2503.14918` is cited only by `2606.24878` (Sivashankar), `2611.01915` (Wang–Wang–Yue), and `2612.20621` (Shan, transversal bounds $44\tau \le 9n + 7m$). None improves $f(n, r)$.
- `python3 -I ops/dcs.py` with five targeted queries (`descriptions.description:"cover number" AND descriptions.description:"intersecting"`, `descriptions.description:"Erdős–Lovász"`, `descriptions.description:"wreath product" AND descriptions.description:"hypergraph"`, `creators.name:Sivashankar`, `creators.name:Bucic`): zero hits removing the $\log(n/r)$ factor from $f(n, r)$. Also inspected `arXiv:2611.36499` (Iarovikova, ground sets of set-pair systems and maximal intersecting families — unrelated).
- `python3 -I ops/hexa.py 'wreath product' 'Bucić' 'Erdős–Lovász' 'intersecting hypergraphs with large cover'` and `hexagrep.py '2503\.14918|Buci|Sivashankar|wreath product|cover number.*intersecting'`: zero hits on $f(n, r)$ (only `2612.10134` on double-critical graphs).
- Staggered GitHub repo searches (`Bucic Sivashankar`, `Jain Sivashankar`, `Erdos Lovasz cover`, `intersecting hypergraph cover`, `wreath product hypergraph`, `space constrained hypergraph`, `erdos 21`): found only `Osman209/g6-equals-17` (on $g(6)=17$ and lower bounds on $g(r)$) and earlier Lean formalization repos; zero hits on $f(n, r)$.
- Staggered GitHub code searches (`"2503.14918"`, `"Bucic" "cover number"`): only bibliographic indices (`open-problems-catalog`, `rss_fetch`, `erdos-frontier-atlas`, Sivashankar's website) and `bucic_et_al_2019` on monochromatic trees.
- GitHub issues/PRs searches (`"Erdos 21"`, `"Sivashankar"`, `"Bucic cover"`, and `repo:1337isnot1337/solved-conjectures 21`): zero hits on $f(n, r)$.
- Checked all branches of related repos:
  - `ToskElCalcetin/erdos-lean`: `main` only.
  - `alpalbayrak91-boop/erdos21-573-palomar`: `main`, `feat/PALOMAR-E21-573-DAR-IMPORT-VE-KAYIT-20261207`, `feat/oss-community-health-100-20261211`.
  - `Inaccessible-Aleph/erdos-21-proofs`: `main` only (README confirms $8r/3-3$, $f(3)=6$, $f(4)=9$).
  - `Osman209/g6-equals-17`: `main`, `p5-concise`, `p5-refined`, `paper-5` (all on $g(6)=17$ and lower bounds on $g(r)$).
- Web searches for `"2503.14918"`, `"Intersecting hypergraphs with large cover number"`, and `"f(n, r)" "Bucić" OR "Sivashankar"`: only confirm publication in *Combinatorial Theory* (2026) with the logarithmic factor in the exponent still open.

## 4. Failed Attempts and Course Corrections

1. **Sivashankar's `+4 -> +3` remark:** Nearly worked on replacing $+4$ by $+3$ in Lemma 2 of `arXiv:2606.24878v2`, until DataCite prior-art search revealed Mohamed Osman (`10.5281/zenodo.23269241`, Oct 2026) already settled it along with $g(6) = 17$ and $3.1108 r$.
2. **Separating $f(n, r)$ from $U(n, n - r + 1, r)$ via single-edge double counting:** Fixing one edge $E_0$ and double-counting $(r-1)$-sets $S$ with $|S \cap E_0| = \alpha r$ against edges $F$ with $|F \cap E_0| = \beta r$ gave $\max_\alpha \min_\beta \frac{1}{r}\ln R_{\alpha r}(\beta r) = E_{\text{non-int}}(c)$ attained at $\alpha = \beta = 1/c$, failing to yield an exponential separation.
3. **Cross-intersecting $(H_2, H_2^{(+)})$ to fix divisibility:** Attempted to place an $r_2$-uniform critical $H_2$ and an $(r_2+1)$-uniform critical $H_2^{(+)}$ on the same block so they cross-intersect. Proved impossible in two lines: any edge $e \in H_2$ would be an $r_2$-cover of $H_2^{(+)}$, contradicting $\tau(H_2^{(+)}) = r_2 + 1$.
4. **One-shot $+t$ randomized augmentation:** Replacing BJS Lemma 8 by sampling $t$-subsets and $r$-subsets of an auxiliary set $U$ of size $r + t - 1$ still lost $\binom{r+t-1}{t} \approx (r/t)^t$ when $S$ put $0$ vertices in $V$ and $r - 1$ vertices in $U$, re-introducing $\log r$ in the exponent.
5. **Weighted $K_{2r_1 - 1}$ with weights in $\{r_2, r_2 + 1\}$:** Taking all subsets of exact weight $r$ on a set of total weight $2r - 1$ guarantees the intersecting property, but fails $\tau_w = r$ because a subset of weight $\ge r$ consisting solely of $(r_2 + 1)$-weighted vertices may have no subset summing to $r$ when $r_1 \ll r_2$.
6. **Resolved via $\mathrm{PG}(2, 3) \setminus \{D_1\}$ + CRT + two-level record counting:** Omitting one line $D_1$ of $\mathrm{PG}(2, 3)$ gives two disjoint weight classes ($w_0 = k_0 m_0$ outside $D_1$, $w_1 = k_1 m_1$ on $D_1$) with every retained line summing to $3 w_0 + w_1 = r$. Using CRT in two dual parameterizations ($m_1 = m_0 + 1$ for $n \le \frac{8B}{17} r^{3/2}$ and $k_1 = k_0 + 1$ for $n \ge 32 B r^{3/2}$, padded across the constant-factor middle band) handles every $r \ge 10^5$ (prime or composite) with zero log-exponent loss.

## 5. Doubts and Weakest Points

- **Dependence on Kahn's black-box constant $B$:** Like Bucić–Jain–Sivashankar, our upper bound takes Kahn's linear bound $g(m) \le B m$ (1994) as a black box. Because $B$ is not explicit in Kahn (1994), the overall constant $c_2(B)$ in Theorem 2 is non-explicit, although every coefficient in Theorem 1 (`240`, `8B`, `1872 B`, threshold `r >= 10^5`) is explicit in terms of $B$.
- **Single $\log r$ factor at $n = \Theta(r^2)$:** At $n = \lfloor c r^2 \rfloor$ with small constant $c > 0$, our bound gives $O_c(r \log r)$ rather than $O_c(r)$. The extra $\log r$ comes from the record-counting union bound $(B r)^D n^D$ in Class 3 (recording $D$ missed edges of $H(m_i)$ and $D-1$ outside vertices). Removing that single $\log r$ factor would likely require opening Kahn's construction or applying a local-lemma / nibble step.
- **Proof is by hand, not formalized in Lean 4:** The finite components (Lemma 2.3 on $\mathrm{PG}(2,3)$, Lemmas 2.1–2.2 on extreme points, all exact rational constants and CRT regimes, small subsampled wreath realizations, and the lower bound) are independently verified by two Python scripts, while the full probabilistic union-bound deduction is a written proof that should be read line by line by a referee.
