#!/usr/bin/env python3
"""
Primary verification script for Erdős Problem #94 (Concentric Circles & D_k-Symmetric 2k-Gons).
Pure Python 3 standard library only; zero `assert` statements.
Includes both positive controls (theorems & constructions) and negative controls (necessity of hypotheses).
"""

import math
import random
import sys
import time


def check(cond, msg):
    if not cond:
        print(f"FAIL: {msg}")
        raise SystemExit(1)


def E_reg(n):
    if n < 2:
        return 0
    if n % 2 == 1:
        return (n * n * (n - 1)) // 2
    return (n * n * (2 * n - 3)) // 4


def dist_mults(pts, tol=1e-9):
    """Return sorted list of (sq_dist, multiplicity) for unordered pairs in pts."""
    n = len(pts)
    if n < 2:
        return []
    ds = []
    for i in range(n):
        xi, yi = pts[i]
        for j in range(i + 1, n):
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            ds.append(dx * dx + dy * dy)
    ds.sort()
    out = []
    cur = ds[0]
    cnt = 1
    for d in ds[1:]:
        if d - cur <= tol * max(1.0, d):
            cnt += 1
        else:
            out.append((cur, cnt))
            cur = d
            cnt = 1
    out.append((cur, cnt))
    return out


def energy_from_pts(pts, tol=1e-9):
    return sum(m * m for _, m in dist_mults(pts, tol))


def bipartite_mults(ptsA, ptsB, tol=1e-9):
    """Return sorted list of (sq_dist, multiplicity) for pairs in ptsA x ptsB."""
    ds = []
    for xi, yi in ptsA:
        for xj, yj in ptsB:
            dx = xi - xj
            dy = yi - yj
            ds.append(dx * dx + dy * dy)
    if not ds:
        return []
    ds.sort()
    out = []
    cur = ds[0]
    cnt = 1
    for d in ds[1:]:
        if d - cur <= tol * max(1.0, d):
            cnt += 1
        else:
            out.append((cur, cnt))
            cur = d
            cnt = 1
    out.append((cur, cnt))
    return out


def cross_sum_mults(m1, m2, tol=1e-9):
    """Compute sum_{u} f1(u) * f2(u) from two sorted (sq_dist, mult) lists."""
    i = 0
    j = 0
    tot = 0
    while i < len(m1) and j < len(m2):
        d1, c1 = m1[i]
        d2, c2 = m2[j]
        scale = max(1.0, d1, d2)
        if abs(d1 - d2) <= tol * scale:
            tot += c1 * c2
            i += 1
            j += 1
        elif d1 < d2:
            i += 1
        else:
            j += 1
    return tot


def is_strictly_convex_cyclic(pts, tol=1e-11):
    """Check that cyclic polygon pts is strictly convex (all CCW cross products > tol)."""
    n = len(pts)
    if n < 3:
        return False
    signs = []
    for i in range(n):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % n]
        x2, y2 = pts[(i + 2) % n]
        cross = (x1 - x0) * (y2 - y1) - (y1 - y0) * (x2 - x1)
        if abs(cross) <= tol:
            return False
        signs.append(1 if cross > 0 else -1)
    return all(s == signs[0] for s in signs)


def circle_pts(radius, angles):
    return [(radius * math.cos(t), radius * math.sin(t)) for t in angles]


def test_lemma1_and_neg_control():
    print("[1/6] Testing Lemma 1 (within-circle and single-pair between-circle bounds)...")
    rng = random.Random(9401)
    for trial in range(40):
        k = rng.randint(2, 4)
        radii = sorted(rng.uniform(0.3, 5.0) for _ in range(k))
        # Ensure radii are well-separated
        for idx in range(1, k):
            if radii[idx] - radii[idx - 1] < 0.1:
                radii[idx] = radii[idx - 1] + 0.15
        sets = []
        for idx in range(k):
            m = rng.randint(4, 14)
            if trial % 3 == 0:
                ang = [2.0 * math.pi * j / m + 0.1 * idx for j in range(m)]
            elif trial % 3 == 1:
                N = m + rng.randint(1, 6)
                ang = [2.0 * math.pi * j / N for j in rng.sample(range(N), m)]
            else:
                ang = sorted(rng.uniform(0.0, 2.0 * math.pi) for _ in range(m))
            sets.append(circle_pts(radii[idx], ang))
        for i in range(k):
            ai = len(sets[i])
            mi = dist_mults(sets[i])
            max_f = max((c for _, c in mi), default=0)
            E_i = sum(c * c for _, c in mi)
            check(max_f <= ai, f"f_ii(u)={max_f} > a_i={ai}")
            check(E_i <= (ai * ai * (ai - 1)) // 2, f"E(A_i)={E_i} > a_i^2(a_i-1)/2")
        for i in range(k):
            for j in range(i + 1, k):
                ai, aj = len(sets[i]), len(sets[j])
                mij = bipartite_mults(sets[i], sets[j])
                max_f = max((c for _, c in mij), default=0)
                E_ij = sum(c * c for _, c in mij)
                check(max_f <= 2 * min(ai, aj), f"f_ij(u)={max_f} > 2*min({ai},{aj})")
                check(E_ij <= 2 * ai * aj * min(ai, aj), f"E(A_i,A_j)={E_ij} exceeds bound")

    # Negative control 1: r_1 = 0 breaks f_12(u) <= 2*min(a_1, a_2) and beats E(R_n)
    origin = [(0.0, 0.0)]
    R6 = circle_pts(1.0, [2.0 * math.pi * j / 6 for j in range(6)])
    m01 = bipartite_mults(origin, R6)
    max_f01 = max(c for _, c in m01)
    check(max_f01 == 6 and max_f01 > 2 * min(1, 6), "Negative control failed: r_1=0 should break f_12 <= 2 min")
    for m in range(1, 6):
        Rm = circle_pts(1.0, [2.0 * math.pi * j / (6 * m) for j in range(6 * m)])
        E_with_center = energy_from_pts(origin + Rm)
        E_target = E_reg(6 * m + 1)
        expected_diff = 45 * m * m - 3 * m
        check(
            E_with_center - E_target == expected_diff and expected_diff > 0,
            f"Center obstruction mismatch at m={m}: got {E_with_center - E_target}, expected {expected_diff}",
        )
    print("  OK (40 random/structured multi-circle trials + r_1=0 negative control passed).")


def test_lemma2_inflection():
    print("[2/6] Testing Lemma 2 (palindromic inflection polynomial and Psi'' formula)...")
    rng = random.Random(9402)
    h = 1e-5
    checked_derivs = 0
    for _ in range(500):
        r1 = rng.uniform(0.2, 8.0)
        r2 = rng.uniform(0.2, 8.0)
        r3 = rng.uniform(0.2, 8.0)
        r4 = rng.uniform(0.2, 8.0)
        if abs(min(r1, r2) - min(r3, r4)) < 1e-3 and abs(max(r1, r2) - max(r3, r4)) < 1e-3:
            continue
        c = (r3 * r3 + r4 * r4 - r1 * r1 - r2 * r2) / (2.0 * r3 * r4)
        lam = (r1 * r2) / (r3 * r4)
        check(not (abs(c) < 1e-12 and abs(lam - 1.0) < 1e-12), "(c, lam) == (0, 1) for distinct pairs")

        # Count roots of P(x) = -lam*c*x^2 + (1 - c^2 - lam^2)*x - lam*c in (-1, 1)
        A = -lam * c
        B = 1.0 - c * c - lam * lam
        C = -lam * c
        roots = []
        if abs(A) < 1e-14:
            if abs(B) > 1e-14:
                x = -C / B
                if -1.0 < x < 1.0:
                    roots.append(x)
        else:
            disc = B * B - 4.0 * A * C
            if disc >= 0.0:
                sd = math.sqrt(disc)
                for x in ((-B - sd) / (2.0 * A), (-B + sd) / (2.0 * A)):
                    if -1.0 < x < 1.0:
                        roots.append(x)
        check(len(roots) <= 1, f"P(x) had {len(roots)} roots in (-1, 1)")

        # Numerical check of Psi''(theta) at an interior point of I_dom
        lo_x = max(-1.0, (-1.0 - c) / lam)
        hi_x = min(1.0, (1.0 - c) / lam)
        if hi_x - lo_x > 0.05:
            x0 = 0.5 * (lo_x + hi_x)
            th = math.acos(x0)
            y = c + lam * math.cos(th)
            if abs(y) < 0.98 and 0.02 < th < math.pi - 0.02:
                psi_m = math.acos(c + lam * math.cos(th - h))
                psi_0 = math.acos(c + lam * math.cos(th))
                psi_p = math.acos(c + lam * math.cos(th + h))
                fd2 = (psi_p - 2.0 * psi_0 + psi_m) / (h * h)
                Px = A * x0 * x0 + B * x0 + C
                exact2 = lam * Px / ((1.0 - y * y) ** 1.5)
                err = abs(fd2 - exact2) / max(1.0, abs(exact2))
                check(err < 1e-4, f"Psi'' mismatch: fd={fd2}, exact={exact2}, err={err}")
                checked_derivs += 1

    # Circle-vs-circle case: r1 = r2 != r3 = r4 => 0 roots in (-1, 1)
    for r1, r3 in [(0.5, 1.0), (1.0, 2.5), (3.0, 1.1), (0.99, 1.0)]:
        c = (2 * r3 * r3 - 2 * r1 * r1) / (2 * r3 * r3)
        lam = (r1 * r1) / (r3 * r3)
        for j in range(1, 100):
            x = -1.0 + 2.0 * j / 100.0
            Px = -lam * c * x * x + (1.0 - c * c - lam * lam) * x - lam * c
            expected = -lam * c * (x - 1.0) ** 2
            check(abs(Px - expected) < 1e-12 and abs(Px) > 0.0, "Type I P(x) factorization failed")

    # Negative control 2: identical unordered radius pairs => (c, lam) = (0, 1) and P(x) = 0 identically
    r1, r2 = 1.7, 2.9
    r3, r4 = 2.9, 1.7
    c = (r3 * r3 + r4 * r4 - r1 * r1 - r2 * r2) / (2.0 * r3 * r4)
    lam = (r1 * r2) / (r3 * r4)
    check(abs(c) < 1e-15 and abs(lam - 1.0) < 1e-15, "Negative control 2: identical pairs should yield (0,1)")
    for x in (-0.7, 0.0, 0.4, 0.9):
        Px = -lam * c * x * x + (1.0 - c * c - lam * lam) * x - lam * c
        check(abs(Px) < 1e-14, "Negative control 2: P(x) should vanish identically")

    check(checked_derivs >= 100, f"Too few derivative checks: {checked_derivs}")
    print(f"  OK (500 radius 4-tuples, {checked_derivs} Psi'' finite-difference checks, Type I & neg control passed).")


def test_lemma4_and_theorem1():
    print("[3/6] Testing Lemma 4 (Type I/II/III cross-term bounds) & Theorem 1...")
    rng = random.Random(9403)
    configs = [
        # Special coincidence-rich configurations
        ([1.0, math.sqrt(3.0)], [
            [2.0 * math.pi * j / 6 for j in range(6)],
            [(2 * j + 1) * math.pi / 6 for j in range(6)],
        ]),
        ([1.0, math.sqrt(3.0) - 1.0], [
            [2.0 * math.pi * j / 3 for j in range(3)],
            [(2 * j + 1) * math.pi / 3 for j in range(3)],
        ]),
        ([1.0, math.sqrt(2.0), math.sqrt(3.0)], [
            [2.0 * math.pi * j / 12 for j in range(12)],
            [2.0 * math.pi * j / 12 for j in range(12)],
            [2.0 * math.pi * j / 12 for j in range(12)],
        ]),
        ([0.6, 1.0, 1.4, 1.9], [
            [2.0 * math.pi * j / 10 for j in range(10)],
            [2.0 * math.pi * j / 15 for j in range(15)],
            [2.0 * math.pi * j / 10 for j in range(10)],
            [2.0 * math.pi * j / 8 for j in range(8)],
        ]),
    ]
    # Add 20 random multi-circle configs
    for _ in range(20):
        k = rng.randint(2, 4)
        radii = sorted(rng.uniform(0.5, 4.0) for _ in range(k))
        for idx in range(1, k):
            if radii[idx] - radii[idx - 1] < 0.15:
                radii[idx] = radii[idx - 1] + 0.2
        angs = []
        for _ in range(k):
            m = rng.randint(5, 14)
            N = rng.choice([m, 2 * m, 24, 30])
            if N >= m:
                angs.append([2.0 * math.pi * j / N for j in rng.sample(range(N), m)])
            else:
                angs.append([2.0 * math.pi * j / m for j in range(m)])
        configs.append((radii, angs))

    for radii, angs in configs:
        k = len(radii)
        sets = [circle_pts(radii[i], angs[i]) for i in range(k)]
        sizes = [len(s) for s in sets]
        all_pts = [p for s in sets for p in s]
        E_total = energy_from_pts(all_pts)

        # Build multiplicity tables per pair (i <= j)
        pair_keys = [(i, j) for i in range(k) for j in range(i, k)]
        mult_map = {}
        for i, j in pair_keys:
            if i == j:
                mult_map[(i, i)] = dist_mults(sets[i])
            else:
                mult_map[(i, j)] = bipartite_mults(sets[i], sets[j])

        # Exact decomposition check: E_total == sum E_pair + 2 sum_{p < q} T_{p, q}
        diag_sum = sum(sum(c * c for _, c in mult_map[pk]) for pk in pair_keys)
        cross_exact = 0
        cross_bound = 0.0
        for idx1 in range(len(pair_keys)):
            i, j = pair_keys[idx1]
            for idx2 in range(idx1 + 1, len(pair_keys)):
                ip, jp = pair_keys[idx2]
                t_val = cross_sum_mults(mult_map[(i, j)], mult_map[(ip, jp)])
                cross_exact += 2 * t_val
                ai, aj, aip, ajp = sizes[i], sizes[j], sizes[ip], sizes[jp]
                if i == j and ip == jp:
                    bnd = 8.0 * ((ai * aip) ** (4.0 / 3.0)) + 9.0 * ai * aip
                elif i == j and ip < jp:
                    bnd = 32.0 * (ai ** (4.0 / 3.0)) * ((aip * ajp) ** (2.0 / 3.0)) + 16.0 * ai * (aip + ajp) + 5.0 * ai * min(aip, ajp)
                elif i < j and ip == jp:
                    bnd = 32.0 * (aip ** (4.0 / 3.0)) * ((ai * aj) ** (2.0 / 3.0)) + 16.0 * aip * (ai + aj) + 5.0 * aip * min(ai, aj)
                else:
                    bnd = 64.0 * ((ai * aj * aip * ajp) ** (2.0 / 3.0)) + 16.0 * (ai + aj) * (aip + ajp) + 12.0 * min(ai, aj) * min(aip, ajp)
                check(t_val <= bnd + 1e-9, f"Cross bound failed: {t_val} > {bnd} for ({i},{j}) vs ({ip},{jp})")
                cross_bound += 2.0 * bnd

        check(E_total == diag_sum + cross_exact, f"Exact decomposition mismatch: {E_total} != {diag_sum + cross_exact}")
        Q_val = sum((a * a * (a - 1)) // 2 for a in sizes)
        for i in range(k):
            for j in range(i + 1, k):
                Q_val += 2 * sizes[i] * sizes[j] * min(sizes[i], sizes[j])
        check(diag_sum <= Q_val, f"diag_sum={diag_sum} > Q={Q_val}")
        check(E_total <= Q_val + cross_bound + 1e-9, f"Theorem 1 failed: {E_total} > {Q_val + cross_bound}")

    print(f"  OK ({len(configs)} multi-circle configurations verified exact decomposition & all Type I/II/III bounds).")


def test_theorem2_algebra_and_sharpness():
    print("[4/6] Testing Theorem 2 (Q_0 envelope, sharpness families, and explicit thresholds)...")
    rng = random.Random(9404)

    def Q0(a):
        s = sorted(a, reverse=True)
        tot = 0.5 * sum(x ** 3 for x in s)
        for i in range(len(s)):
            for j in range(i + 1, len(s)):
                tot += 2.0 * s[i] * s[j] * s[j]
        return tot

    # Exact algebraic identity and inequalities over 20,000 random distributions
    for _ in range(20000):
        k = rng.randint(2, 7)
        a = sorted((rng.uniform(0.0, 10.0) for _ in range(k)), reverse=True)
        n = sum(a)
        q = Q0(a)
        # Identity: Q0 = sum a_i^2 (n - a_i/2) - sum_{i<j} a_i a_j (a_i - a_j)
        rhs = sum(x * x * (n - 0.5 * x) for x in a)
        for i in range(k):
            for j in range(i + 1, k):
                rhs -= a[i] * a[j] * (a[i] - a[j])
        check(abs(q - rhs) <= 1e-9 * (n ** 3), f"Q0 algebraic identity error: {q} vs {rhs}")

        alpha = a[0] / n
        s = n - a[0]
        if alpha <= 0.5:
            check(q <= alpha * (1.0 - 0.5 * alpha) * (n ** 3) + 1e-9 * (n ** 3), "alpha<=1/2 bound failed")
            check(q <= 0.375 * (n ** 3) + 1e-9 * (n ** 3), "3/8 n^3 bound failed")
        else:
            deficit = 0.5 * (n ** 3) - q
            exact_2 = 0.5 * s * (n - s) * (3.0 * n - 4.0 * s)
            check(deficit >= exact_2 - 1e-9 * (n ** 3), "s<=n/2 exact deficit bound failed")
            check(deficit >= 0.25 * s * n * n - 1e-9 * (n ** 3), "1/4 s n^2 deficit bound failed")

    # Sharpness 1: Balanced k concentric regular m-gons (k = 2, 3, 4) with irrational-like radii
    for k in (2, 3, 4):
        radii = [1.0 + 0.17320508 * i + 0.0131 * i * i for i in range(k)]
        for m in (7, 11, 15):
            n = k * m
            pts = []
            for i in range(k):
                pts.extend(circle_pts(radii[i], [2.0 * math.pi * j / m for j in range(m)]))
            E_val = energy_from_pts(pts)
            # No-coincidence lower bound for odd m:
            # k * m^2(m-1)/2 + C(k,2) * (1^2 + (m-1)/2 * 2^2) * m^2 = (2k-1)/(2k^2) n^3 - O(n^2)
            expected_no_coinc = k * (m * m * (m - 1)) // 2 + (k * (k - 1) // 2) * (m * m * (2 * m - 1))
            check(E_val >= expected_no_coinc, f"Balanced k={k}, m={m}: {E_val} < {expected_no_coinc}")
            leading = (2 * k - 1) / (2.0 * k * k)
            ratio = E_val / (n ** 3)
            check(abs(ratio - leading) < 2.0 / m, f"Balanced sharpness ratio off: {ratio} vs {leading}")

    # Sharpness 2: Unbalanced k=2 with a | b (b = q*a)
    for q in (1, 2, 3, 4):
        a = 9
        b = q * a
        n = a + b
        alpha = 1.0 / (q + 1)
        pts = circle_pts(1.0, [2.0 * math.pi * j / a for j in range(a)]) + circle_pts(
            1.7320508075688772, [2.0 * math.pi * j / b for j in range(b)]
        )
        E_val = energy_from_pts(pts)
        # Exact theoretical no-coincidence lower bound for odd a, b = q*a:
        # E(R_a) + E(R_b) + E(A, B); since A' subset B', r_AB(w) = a for all b rotations in R_b!
        # Wait: w=1 gives f_AB(r2-r1)=a; w=-1 (if b even) gives f_AB(r2+r1)=a; remaining pairs give 2a.
        if b % 2 == 1:
            E_ab = a * a + ((b - 1) // 2) * (2 * a) ** 2
        else:
            E_ab = 2 * a * a + ((b - 2) // 2) * (2 * a) ** 2
        expected = E_reg(a) + E_reg(b) + E_ab
        check(E_val >= expected, f"Unbalanced q={q}: {E_val} < {expected}")
        lead_coeff = 0.5 - 1.5 * alpha + 3.5 * alpha * alpha - 2.0 * alpha ** 3
        check(abs(E_val / (n ** 3) - lead_coeff) < 0.05, f"Unbalanced sharpness ratio off for q={q}")

    # Explicit thresholds verification (plus negative controls just below threshold)
    a0 = 145 ** 3
    check(a0 == 3048625, "145^3 arithmetic")
    check(a0 - 144.0 * (a0 ** (2.0 / 3.0)) - 168.0 > 0.0, "k=2 threshold a0 failed")
    a_bad = 144 ** 3
    check(a_bad - 144.0 * (a_bad ** (2.0 / 3.0)) - 168.0 < 0.0, "Negative control: 144^3 should fail sufficient inequality")

    for k in range(2, 41):
        s0 = (961 ** 3) * ((k - 1) ** 4)
        lhs1 = 0.25 * s0 - 240.0 * ((k - 1) ** (4.0 / 3.0)) * (s0 ** (2.0 / 3.0)) - 66.0 * ((k - 1) ** 2)
        lhs2 = 0.125 * s0 - 16.0 * (k ** (4.0 / 3.0)) * (s0 ** (2.0 / 3.0)) - 66.0 * ((k - 1) ** 2)
        check(lhs1 > 0.0 and lhs2 > 0.0, f"General k={k} threshold s0 failed: {lhs1}, {lhs2}")

    print("  OK (20,000 Q_0 trials, balanced & unbalanced sharpness families, and all thresholds verified).")


def test_theorem3_Dk_classification():
    print("[5/6] Testing Theorem 3 (exact D_k-symmetric two-circle convex 2k-gon classification)...")
    # k = 2 (n = 4): 60-degree rhombus beats square
    r_rhomb = 1.0 / math.sqrt(3.0)
    rhomb = []
    for j in range(2):
        rhomb.append((math.cos(2.0 * math.pi * j / 2), math.sin(2.0 * math.pi * j / 2)))
        rhomb.append((r_rhomb * math.cos((2 * j + 1) * math.pi / 2), r_rhomb * math.sin((2 * j + 1) * math.pi / 2)))
    check(is_strictly_convex_cyclic(rhomb), "Rhombus should be strictly convex")
    check(energy_from_pts(rhomb) == 26 and E_reg(4) == 20, "Rhombus E=26 vs square E=20 failed")

    # k = 3..25: check exact two-value formula, strict interlacing, and ALL candidate coincidence radii
    for k in range(3, 26):
        n = 2 * k
        lo = math.cos(math.pi / k)
        if k % 2 == 1:
            r_star = 2.0 * math.cos(math.pi / (2 * k)) - 1.0
            E_star_expected = 3 * (k ** 3)
            E_gen_expected = 3 * (k ** 3) - 2 * (k ** 2)
        else:
            r_star = (lo + math.sqrt(lo * lo + 3.0)) / 3.0
            E_star_expected = 3 * (k ** 3) + (k * k) // 2
            E_gen_expected = 3 * (k ** 3) - (3 * k * k) // 2

        check(lo < r_star < 1.0, f"r_star out of convexity interval for k={k}")

        # Build cyclic polygon at r_star and verify strict convexity + exact energy
        def build_Pkr(k_val, r_val):
            pts = []
            for j in range(k_val):
                t1 = 2.0 * math.pi * j / k_val
                t2 = (2 * j + 1) * math.pi / k_val
                pts.append((math.cos(t1), math.sin(t1)))
                pts.append((r_val * math.cos(t2), r_val * math.sin(t2)))
            return pts

        P_star = build_Pkr(k, r_star)
        check(is_strictly_convex_cyclic(P_star), f"P_{{k,r*}} not strictly convex at k={k}")
        E_star_got = energy_from_pts(P_star)
        check(E_star_got == E_star_expected, f"k={k} at r*: got {E_star_got}, expected {E_star_expected}")

        if k == 3:
            check(E_star_got == 81 and E_reg(6) == 81, "k=3 tie 81 == 81 failed")
        else:
            check(E_star_got < E_reg(n), f"k={k}: E_star={E_star_got} not < E_reg({n})={E_reg(n)}")

        # Exhaustively solve EVERY pair coincidence equation a_i=b_j, a_i=c_j, b_i=c_j in (cos(pi/k), 1)
        aa = [4.0 * math.sin(math.pi * j / k) ** 2 for j in range(1, k // 2 + 1)]
        ab_c = [math.cos((2 * j + 1) * math.pi / k) for j in range((k + 1) // 2)]
        roots_in_open = []
        # b_i = a_j
        for x in aa:
            for y in aa:
                r = math.sqrt(x / y)
                if lo + 1e-11 < r < 1.0 - 1e-11:
                    roots_in_open.append(r)
        # a_i = c_j: r^2 - 2c r + (1 - x) = 0
        for x in aa:
            for c in ab_c:
                disc = 4.0 * c * c - 4.0 * (1.0 - x)
                if disc >= 0.0:
                    sd = math.sqrt(disc)
                    for r in (c - 0.5 * sd, c + 0.5 * sd):
                        if lo + 1e-11 < r < 1.0 - 1e-11:
                            roots_in_open.append(r)
        # b_i = c_j: (1 - y) r^2 - 2c r + 1 = 0
        for y in aa:
            for c in ab_c:
                Acoef = 1.0 - y
                if abs(Acoef) < 1e-12:
                    if abs(c) > 1e-12:
                        r = 1.0 / (2.0 * c)
                        if lo + 1e-11 < r < 1.0 - 1e-11:
                            roots_in_open.append(r)
                else:
                    disc = 4.0 * c * c - 4.0 * Acoef
                    if disc >= 0.0:
                        sd = math.sqrt(disc)
                        for r in ((2.0 * c - sd) / (2.0 * Acoef), (2.0 * c + sd) / (2.0 * Acoef)):
                            if lo + 1e-11 < r < 1.0 - 1e-11:
                                roots_in_open.append(r)

        check(len(roots_in_open) == 1, f"k={k}: expected 1 coincidence root in (lo,1), found {roots_in_open}")
        check(abs(roots_in_open[0] - r_star) < 1e-10, f"k={k}: root {roots_in_open[0]} != r* {r_star}")

        # Verify generic radii strictly below and above r_star give exact E_gen_expected
        for r_gen in (0.5 * (lo + r_star), 0.5 * (r_star + 1.0)):
            P_gen = build_Pkr(k, r_gen)
            check(is_strictly_convex_cyclic(P_gen), f"P_{{k,r_gen}} not convex at k={k}")
            E_gen_got = energy_from_pts(P_gen)
            check(E_gen_got == E_gen_expected, f"k={k} generic r: got {E_gen_got}, expected {E_gen_expected}")

        # Negative control 3: boundary r = cos(pi/k) fails strict convexity (collinear triples!)
        P_bnd = build_Pkr(k, lo)
        check(not is_strictly_convex_cyclic(P_bnd), f"Negative control 3 failed: r=cos(pi/{k}) should not be strictly convex")

    print("  OK (k=2 rhombus + k=3..25 exact two-value spectrum, unique coincidence root, and convexity boundary negative control passed).")


def test_nonconvex_obstruction_n12():
    print("[6/6] Testing non-convex two-circle obstruction at n = 12 (a = b = 6)...")
    A = circle_pts(1.0, [2.0 * math.pi * j / 6 for j in range(6)])
    B = circle_pts(math.sqrt(3.0), [(2 * j + 1) * math.pi / 6 for j in range(6)])
    E_12 = energy_from_pts(A + B)
    check(E_12 == 882 and E_reg(12) == 756 and E_12 > E_reg(12), f"n=12 obstruction failed: E={E_12}")
    # Verify non-convexity: inner radius 1 < outer apothem sqrt(3)*cos(pi/6) = 1.5
    check(1.0 < math.sqrt(3.0) * math.cos(math.pi / 6.0), "Inner hexagon should lie strictly inside outer hexagon")
    print("  OK (n=12 non-convex two-circle obstruction E=882 > 756=E(R_12) verified).")


def main():
    t0 = time.time()
    test_lemma1_and_neg_control()
    test_lemma2_inflection()
    test_lemma4_and_theorem1()
    test_theorem2_algebra_and_sharpness()
    test_theorem3_Dk_classification()
    test_nonconvex_obstruction_n12()
    dt = time.time() - t0
    print(f"ALL CHECKS PASSED in {dt:.2f}s (verify_all.py).")


if __name__ == "__main__":
    main()
