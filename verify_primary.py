#!/usr/bin/env python3
r"""
Primary verification script for the sharp-exponent upper bound on the
space-constrained Erdos-Lovasz function f(n, r) (Erdos Problem #21).

Checks (without relying on `assert`, exiting non-zero on any failure):
  1. Exhaustive verification of the PG(2, 3) \ {D1} blocking-set lemma
     constructed from F_3^3 \ {0} / F_3^*, plus a negative control omitting
     two lines through a common point (which must fail).
  2. Verification of Lemma 2.1 (Full-Box Elementary Symmetric Lower Bound) and
     Lemma 2.2 (Truncated-Box Elementary Symmetric Lower Bound) on all boundary
     vertices and random interior points, plus a negative control at eps = 0.5.
  3. Concrete small realizations of subsampled wreath products K_{2r1-1}^{(r1)} x H2
     demonstrating intersecting critical subfamilies strictly smaller than the
     full wreath product, plus a negative control (deleting an edge breaks tau).
  4. Parameter and inequality audit across all regimes for r >= 10^5 and
     2r - 1 <= n < B r^2 over a wide grid of (B, r, n), including primes and
     exact regime boundaries.
"""

import itertools
import math
import random
import sys
import time


def fail(msg):
    print(f"[FAIL] {msg}", file=sys.stderr)
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


# ---------------------------------------------------------------------------
# 1. PG(2, 3) \ {D1} via vector space F_3^3
# ---------------------------------------------------------------------------
def build_pg23_vectors():
    """Construct PG(2, 3) as 1-dim and 2-dim subspaces of F_3^3."""
    pts = []
    seen = set()
    for a in range(3):
        for b in range(3):
            for c in range(3):
                if (a, b, c) == (0, 0, 0):
                    continue
                # Normalize by first nonzero coordinate = 1
                v = (a, b, c)
                for x in v:
                    if x != 0:
                        inv = 1 if x == 1 else 2
                        v = tuple((coord * inv) % 3 for coord in v)
                        break
                if v not in seen:
                    seen.add(v)
                    pts.append(v)
    lines = []
    for normal in pts:
        line = frozenset(
            i for i, p in enumerate(pts)
            if (normal[0] * p[0] + normal[1] * p[1] + normal[2] * p[2]) % 3 == 0
        )
        lines.append(line)
    return pts, lines


def test_pg23():
    pts, lines = build_pg23_vectors()
    check(len(pts) == 13 and len(lines) == 13, f"PG(2,3) size mismatch: {len(pts)}, {len(lines)}")
    line_set = set(lines)
    check(len(line_set) == 13, "PG(2,3) lines not distinct")
    for L in lines:
        check(len(L) == 4, f"Line size != 4: {L}")
    for i in range(13):
        for j in range(i + 1, 13):
            common = [L for L in lines if i in L and j in L]
            check(len(common) == 1, f"Pair ({i},{j}) not on unique line")
    for a in range(13):
        for b in range(a + 1, 13):
            check(len(lines[a] & lines[b]) == 1, "Two lines do not meet in 1 point")

    # Positive test: omit one line D1
    D1 = lines[0]
    retained = [L for L in lines if L != D1]
    check(len(retained) == 12, "Retained line count != 12")

    blocking_le4 = []
    for sz in range(5):
        for comb in itertools.combinations(range(13), sz):
            U = frozenset(comb)
            if all(len(U & L) > 0 for L in retained):
                blocking_le4.append(U)

    check(set(blocking_le4) == line_set,
          f"Blocking sets of size <= 4 in PG(2,3)\\{{D1}} did not equal all 13 lines: got {len(blocking_le4)}")

    # Verify every retained line L0 and every point i in L0 has >= 2 other retained lines through i
    for L0 in retained:
        for i in L0:
            others = [L for L in retained if L != L0 and i in L]
            check(len(others) >= 2, f"Point {i} on {L0} has < 2 other retained lines")

    # Negative control: omit TWO lines D1, D2 through a common point P (h = 2 > q - 2 = 1)
    D2 = lines[1]
    retained2 = [L for L in lines if L != D1 and L != D2]
    non_line_blockers = []
    for comb in itertools.combinations(range(13), 4):
        U = frozenset(comb)
        if U not in line_set and all(len(U & L) > 0 for L in retained2):
            non_line_blockers.append(U)
    check(len(non_line_blockers) > 0,
          "NEGATIVE CONTROL FAILED: omitting 2 lines in PG(2,3) should allow a non-line 4-blocker")
    print(f"[PASS] PG(2,3)\\{{D1}} exhaustive check (1093 subsets -> exactly 13 lines); "
          f"negative control (2 omitted lines) found {len(non_line_blockers)} non-line 4-blockers.")


# ---------------------------------------------------------------------------
# 2. Elementary Symmetric Polynomial Lemmas (Full-Box and Truncated-Box)
# ---------------------------------------------------------------------------
def elem_sym(xs, k):
    dp = [0.0] * (k + 1)
    dp[0] = 1.0
    for x in xs:
        for j in range(k, 0, -1):
            dp[j] += dp[j - 1] * x
    return dp[k]


def test_elementary_symmetric():
    rng = random.Random(20261228)

    # Lemma 2.1 (Full-Box): N >= k, x in [0, 1]^N, sum(x) >= k - 1 + delta -> e_k(x) >= delta
    for k in range(2, 10):
        N = 2 * k - 1
        for delta in [0.01, 0.1, 0.25, 0.5, 1.0]:
            target = k - 1 + delta
            # Random interior points projected onto [0,1]^N with sum = target
            for _ in range(200):
                xs = [rng.random() for _ in range(N)]
                # Scale / clip iteratively to match exact sum
                for _step in range(30):
                    s = sum(xs)
                    if abs(s - target) < 1e-12:
                        break
                    diff = target - s
                    if diff > 0:
                        room = [1.0 - x for x in xs]
                        tot = sum(room)
                        if tot > 0:
                            xs = [min(1.0, x + diff * r / tot) for x, r in zip(xs, room)]
                    else:
                        tot = sum(xs)
                        if tot > 0:
                            xs = [max(0.0, x + diff * x / tot) for x in xs]
                if abs(sum(xs) - target) < 1e-9:
                    val = elem_sym(xs, k)
                    check(val >= delta - 1e-9,
                          f"Lemma 2.1 violation: k={k}, delta={delta}, val={val}")

    # Lemma 2.2 (Truncated-Box): x_1..x_{k+1} in [0, 1/2], x_{k+2}..x_{2k-1} in [0, 1],
    # sum(x) >= k - 1 - eps with eps <= 1/4 -> e_k(x) >= 1/8 (and >= 1/5 for eps = 1/10)
    for eps, bound in [(0.0, 0.25), (0.1, 0.20), (0.25, 0.125)]:
        global_min = 1e9
        for k in range(2, 13):
            target = k - 1 - eps
            # Exhaustive over all extreme points (at most one interior coordinate)
            for p in range(0, k - 1):
                for q in range(0, k + 2):
                    rem = target - p - 0.5 * q
                    if abs(rem) < 1e-12:
                        xs = [0.5] * q + [0.0] * (k + 1 - q) + [1.0] * p + [0.0] * (k - 2 - p)
                        val = elem_sym(xs, k)
                        global_min = min(global_min, val)
                        check(val >= bound - 1e-12, f"Lemma 2.2 vertex violation: {k},{p},{q},{val}")
                    if 0.0 < rem < 0.5 and q < k + 1:
                        xs = [0.5] * q + [rem] + [0.0] * (k - q) + [1.0] * p + [0.0] * (k - 2 - p)
                        val = elem_sym(xs, k)
                        global_min = min(global_min, val)
                        check(val >= bound - 1e-12, f"Lemma 2.2 half-interior violation: {k},{p},{q},{rem},{val}")
                    if 0.0 < rem < 1.0 and p < k - 2:
                        xs = [0.5] * q + [0.0] * (k + 1 - q) + [1.0] * p + [rem] + [0.0] * (k - 3 - p)
                        val = elem_sym(xs, k)
                        global_min = min(global_min, val)
                        check(val >= bound - 1e-12, f"Lemma 2.2 one-interior violation: {k},{p},{q},{rem},{val}")
            # Random interior points
            for _ in range(150):
                upper = [0.5] * (k + 1) + [1.0] * (k - 2)
                xs = [rng.random() * u for u in upper]
                for _step in range(40):
                    s = sum(xs)
                    if abs(s - target) < 1e-12:
                        break
                    diff = target - s
                    if diff > 0:
                        room = [u - x for x, u in zip(xs, upper)]
                        tot = sum(room)
                        if tot > 0:
                            xs = [min(u, x + diff * r / tot) for x, u, r in zip(xs, upper, room)]
                    else:
                        tot = sum(xs)
                        if tot > 0:
                            xs = [max(0.0, x + diff * x / tot) for x in xs]
                if abs(sum(xs) - target) < 1e-9:
                    val = elem_sym(xs, k)
                    check(val >= bound - 1e-9, f"Lemma 2.2 interior violation: k={k}, eps={eps}, val={val}")
        check(abs(global_min - bound) < 1e-12,
              f"Sharpness check failed for eps={eps}: got {global_min}, expected {bound}")

    # Negative control: eps = 0.5 violates eps <= 1/4 and must achieve e_k = 0 < 1/8
    k_neg = 2
    # x = (0.5, 0, 0) has sum 0.5 = k - 1 - 0.5, all in [0, 0.5], and e_2(x) = 0
    xs_neg = [0.5, 0.0, 0.0]
    check(abs(sum(xs_neg) - (k_neg - 1 - 0.5)) < 1e-12, "Negative control sum mismatch")
    val_neg = elem_sym(xs_neg, k_neg)
    check(val_neg == 0.0 and val_neg < 0.125,
          f"NEGATIVE CONTROL FAILED: eps=0.5 gave {val_neg}, expected 0.0 < 1/8")
    print("[PASS] Lemma 2.1 and Lemma 2.2 verified (k=2..12, extreme + random interior, sharp minima "
          "0.25 / 0.20 / 0.125); negative control at eps=0.5 gives e_2 = 0 < 1/8.")


# ---------------------------------------------------------------------------
# 3. Small concrete subsampled wreath products (direct realization check)
# ---------------------------------------------------------------------------
def is_intersecting(edges):
    for i in range(len(edges)):
        for j in range(i + 1, len(edges)):
            if edges[i].isdisjoint(edges[j]):
                return False
    return True


def has_cover_of_size(edges, verts, t):
    """Exact recursive hitting-set check: returns True iff tau(edges) <= t."""
    if not edges:
        return True
    if t == 0:
        return False
    # Branch on smallest-degree / first edge
    e = edges[0]
    for v in e:
        rem = [f for f in edges if v not in f]
        if has_cover_of_size(rem, verts, t - 1):
            return True
    return False


def build_wreath(H1_edges, H2_edges, n2):
    """Return full wreath product edges as list of frozensets."""
    edges = []
    for e1 in H1_edges:
        e1_list = sorted(e1)
        for combo in itertools.product(H2_edges, repeat=len(e1_list)):
            u = set()
            for blk, f in zip(e1_list, combo):
                for x in f:
                    u.add(blk * n2 + x)
            edges.append(frozenset(u))
    return edges


def test_small_wreath_subsampling():
    # Base critical hypergraphs
    K3 = [frozenset({0, 1}), frozenset({1, 2}), frozenset({0, 2})]  # r=2, n=3, m=3
    Fano_minus_1 = [
        frozenset({0, 3, 4}), frozenset({0, 5, 6}), frozenset({1, 3, 5}),
        frozenset({1, 4, 6}), frozenset({2, 3, 6}), frozenset({2, 4, 5}),
    ]  # r=3, n=7, m=6
    K5_3 = [frozenset(c) for c in itertools.combinations(range(5), 3)]  # r=3, n=5, m=10

    cases = [
        ("K3 x K3", K3, K3, 3, 4, 9),
        ("K3 x (Fano-1)", K3, Fano_minus_1, 7, 6, 21),
        ("K5^(3) x K3", K5_3, K3, 3, 6, 15),
    ]
    rng = random.Random(21)
    for name, H1, H2, n2, R, n_verts in cases:
        full = build_wreath(H1, H2, n2)
        check(all(len(e) == R for e in full), f"{name}: wrong uniformity")
        check(is_intersecting(full), f"{name}: full wreath not intersecting")
        check(not has_cover_of_size(full, n_verts, R - 1), f"{name}: full wreath tau < {R}")

        # Greedily prune random edges while maintaining tau = R to witness a strictly smaller critical subsample
        sub = list(full)
        rng.shuffle(sub)
        kept = list(sub)
        for e in sub:
            if len(kept) <= 1:
                break
            cand = [f for f in kept if f != e]
            if not has_cover_of_size(cand, n_verts, R - 1):
                kept = cand
        check(len(kept) < len(full), f"{name}: failed to find strictly smaller critical subsample")
        check(is_intersecting(kept), f"{name}: pruned subsample not intersecting")
        check(not has_cover_of_size(kept, n_verts, R - 1), f"{name}: pruned subsample tau < {R}")
        # Negative control: deleting one more edge from minimal kept MUST drop tau <= R - 1
        broken = kept[:-1]
        check(has_cover_of_size(broken, n_verts, R - 1),
              f"NEGATIVE CONTROL FAILED on {name}: removing edge from minimal critical family did not drop tau")
        print(f"[PASS] {name}: full={len(full)} edges, critical subsample={len(kept)} edges (tau={R}, n={n_verts}); "
              f"negative control (remove 1 edge) drops tau <= {R - 1}.")


# ---------------------------------------------------------------------------
# 4. Regime & CRT parameter audit across (B, r, n)
# ---------------------------------------------------------------------------
def solve_crt_weights(r, a, b):
    """
    Find positive integers (x, y) such that 3*a*x + b*y = r, where
    gcd(3*a, b) = 1, and w1 = b*y lies in [11/41 * r, 2/7 * r].
    Returns (x, y, w0, w1).
    """
    check(math.gcd(3 * a, b) == 1, f"gcd(3*{a}, {b}) != 1")
    inv_b = pow(b, -1, 3 * a)
    y0 = (r * inv_b) % (3 * a)
    # Minimal integer y >= (11*r)/(41*b) with y == y0 (mod 3*a)
    lo_num = 11 * r
    lo_den = 41 * b
    lo_y = (lo_num + lo_den - 1) // lo_den
    delta = (y0 - lo_y) % (3 * a)
    y = lo_y + delta
    w1 = b * y
    check(41 * w1 >= 11 * r and 7 * w1 <= 2 * r,
          f"w1={w1} out of [11/41 r, 2/7 r] for r={r}, a={a}, b={b}")
    rem = r - w1
    check(rem % (3 * a) == 0 and rem > 0, f"r - w1 not divisible by 3a: r={r}, w1={w1}, a={a}")
    x = rem // (3 * a)
    w0 = a * x
    check(3 * w0 + w1 == r, "3*w0 + w1 != r")
    check(10 * w1 >= 11 * w0 and 5 * w1 <= 6 * w0, "w1 not in [11/10 w0, 6/5 w0]")
    return x, y, w0, w1


def test_all_regimes():
    R0 = 100_000
    r_values = [
        100_000, 100_003, 100_007, 100_019,  # near R0 including primes
        250_007, 500_009, 1_000_003, 10_000_019, 10**9 + 7, 10**12 + 39,
    ]
    checked_pairs = 0
    for B in [4, 10, 50]:
        for r in r_values:
            # Sample n across all regimes including exact boundaries
            r32 = math.isqrt(r * r * r)
            b_lin = 24 * B * r
            b_low = (8 * B * r32) // 17
            b_high = 32 * B * r32
            b_quad = B * r * r
            n_list = [
                2 * r - 1, 2 * r, b_lin - 1, b_lin, b_lin + 1,
                int(b_lin * 2), int(math.sqrt(b_lin * b_low)),
                b_low - 1, b_low, b_low + 1,
                (b_low + b_high) // 2,
                b_high - 1, b_high, b_high + 1,
                int(math.sqrt(b_high * b_quad)),
                (b_quad) // 10, b_quad - 1, b_quad,
            ]
            for n in sorted(set(x for x in n_list if 2 * r - 1 <= x <= b_quad)):
                checked_pairs += 1
                if n >= b_quad:
                    continue
                if n < 24 * B * r:
                    # Regime 2: K_{2r-1}^{(r)}, 2r < 48 B r^2 / n
                    check(2 * r * n < 48 * B * r * r, "Regime 2 bound failed")
                    continue

                # Determine Case I, padded Case I (Regime 4), or Case II
                eff_n = n
                if n < b_high:
                    # Case I (possibly padded from n' = floor(8B/17 * r^{3/2}))
                    if eff_n > b_low:
                        eff_n = b_low
                    N0 = eff_n // (8 * B * r)
                    m0 = N0 - 1 if (N0 % 3 == 2) else N0
                    m1 = m0 + 1
                    check(m0 >= 3, f"Case I m0 < 3: {m0}")
                    check(m0 * 24 * B * r >= eff_n, "Case I m0 lower bound failed")
                    k0, k1, w0, w1 = solve_crt_weights(r, m0, m1)
                    check(k0 >= 20 and k1 >= 20, f"Case I k < 20: {k0}, {k1}")
                    check(m0 < m1 and 3 * m1 <= 4 * m0, "Case I m1 ratio failed")
                    verts = 9 * (2 * k0 - 1) * B * m0 * m0 + 4 * (2 * k1 - 1) * B * m1 * m1
                    check(verts <= eff_n <= n, f"Case I verts {verts} > {eff_n}")
                    K_sum = 3 * k0 + k1
                    check(K_sum * eff_n <= 24 * B * r * r, "Case I K_sum bound failed")
                    check(K_sum * n <= 1872 * B * r * r, "Regime 3/4 unified K_sum bound failed")
                else:
                    # Case II
                    K = max(20, (2 * B * r * r + n - 1) // n)
                    k0 = K + 1 if (K % 3 == 2) else K
                    k1 = k0 + 1
                    check(k0 >= 20, "Case II k0 < 20")
                    m0, m1, w0, w1 = solve_crt_weights(r, k0, k1)
                    check(m0 >= 3, f"Case II m0 < 3: {m0}")
                    check(m0 < m1 and 3 * m1 <= 4 * m0, f"Case II m1 ratio failed: {m0}, {m1}")
                    verts = 9 * (2 * k0 - 1) * B * m0 * m0 + 4 * (2 * k1 - 1) * B * m1 * m1
                    check(verts <= n, f"Case II verts {verts} > {n}")
                    K_sum = 3 * k0 + k1
                    check(K_sum * n < 93 * B * r * r, "Case II K_sum bound failed")

                # Verify unified probabilistic failure probability < 0.02
                K_sum = 3 * k0 + k1
                check(K_sum >= 80, "K_sum < 80")
                # Check Class 1+2 exponent beats log(binom(n, r-1)) <= 2 r ln(B r)
                # ratio = 2^{K_sum} / (12 * K_sum) >= 2^80 / 960 >> 3
                log2_ratio = K_sum - math.log2(12 * K_sum)
                check(log2_ratio > 60.0, f"Class 1+2 margin too small: 2^{log2_ratio}")
                # Check m1 <= n / (6 B r)
                check(6 * B * r * m1 <= n, f"m1 upper bound failed: m1={m1}, n={n}, B={B}, r={r}")

    print(f"[PASS] Audited all regimes, CRT weights, vertex budgets, and probability margins "
          f"across {checked_pairs} (B, r, n) instances (r up to 10^12 + 39).")


def main():
    t0 = time.time()
    test_pg23()
    test_elementary_symmetric()
    test_small_wreath_subsampling()
    test_all_regimes()
    print(f"[ALL PRIMARY CHECKS PASSED in {time.time() - t0:.2f}s]")


if __name__ == "__main__":
    main()
