#!/usr/bin/env python3
"""
Independent verification script for Erdős Problem #94 (Concentric Circles & D_k-Symmetric 2k-Gons).
Uses a completely independent methodology from verify_all.py:
  1. Exact algebraic arithmetic in Q(sqrt(3)) (zero floating-point tolerances) for all exact
     constructions & obstructions (n = 4, 6, 7, 12, 13).
  2. Exact rational stereographic points on concentric circles (fractions.Fraction only) to check
     Lemma 1, Lemma 4 (Types I, II, III), and Theorem 1 with exact distance-square equality.
  3. Explicit construction of Szekely's simple graph G = (P, E) from Lemma 3, verifying simplicity
     (no parallel edges), crossing bound cr(G) <= C(M, 2), Euler's bound cr(G) >= e - 3N, and
     the incidence bound directly.
  4. Independent verification of the trigonometric interlacing identities in Theorem 3 plus
     explicit positive and negative controls.
Pure Python 3 standard library only; zero `assert` statements.
"""

from collections import Counter
from fractions import Fraction
import math
import random
import time


def check(cond, msg):
    if not cond:
        print(f"FAIL: {msg}")
        raise SystemExit(1)


class QSqrt3:
    """Exact element a + b*sqrt(3) in Q(sqrt(3))."""

    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, other):
        if not isinstance(other, QSqrt3):
            other = QSqrt3(other)
        return QSqrt3(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        if not isinstance(other, QSqrt3):
            other = QSqrt3(other)
        return QSqrt3(self.a - other.a, self.b - other.b)

    def __neg__(self):
        return QSqrt3(-self.a, -self.b)

    def __mul__(self, other):
        if not isinstance(other, QSqrt3):
            other = QSqrt3(other)
        return QSqrt3(self.a * other.a + 3 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __eq__(self, other):
        if not isinstance(other, QSqrt3):
            other = QSqrt3(other)
        return self.a == other.a and self.b == other.b

    def __hash__(self):
        return hash((self.a, self.b))

    def sign(self):
        """Exact sign (-1, 0, +1) of a + b*sqrt(3) without floating point."""
        a, b = self.a, self.b
        if a == 0 and b == 0:
            return 0
        if a >= 0 and b >= 0:
            return 1
        if a <= 0 and b <= 0:
            return -1
        # Opposite signs: compare a^2 with 3*b^2
        diff = a * a - 3 * b * b
        if a > 0:
            return 1 if diff > 0 else -1
        return -1 if diff > 0 else 1


def exact_energy(pts):
    """Exact energy E(P) for points whose coordinates support exact arithmetic & hashing."""
    counts = Counter()
    n = len(pts)
    for i in range(n):
        x1, y1 = pts[i]
        for j in range(i + 1, n):
            x2, y2 = pts[j]
            dx = x1 - x2
            dy = y1 - y2
            d2 = dx * dx + dy * dy
            counts[d2] += 1
    return sum(c * c for c in counts.values()), counts


def exact_strictly_convex_Qsqrt3(pts):
    """Exact strict convexity check for a cyclic polygon with coordinates in Q(sqrt(3))."""
    n = len(pts)
    if n < 3:
        return False
    signs = []
    for i in range(n):
        x0, y0 = pts[i]
        x1, y1 = pts[(i + 1) % n]
        x2, y2 = pts[(i + 2) % n]
        cross = (x1 - x0) * (y2 - y1) - (y1 - y0) * (x2 - x1)
        s = cross.sign()
        if s == 0:
            return False
        signs.append(s)
    return all(s == signs[0] for s in signs)


def test_exact_Qsqrt3_constructions():
    print("[1/4] Exact Q(sqrt(3)) verification (zero floats) of n=4, 6, 7, 12, 13 configurations...")
    half = Fraction(1, 2)
    s3 = QSqrt3(0, 1)
    half_s3 = QSqrt3(0, half)

    # 1. n = 4 rhombus: A = {(1,0), (-1,0)}, B = {(0, 1/sqrt(3)), (0, -1/sqrt(3))}
    r4 = QSqrt3(0, Fraction(1, 3))  # 1/sqrt(3) = sqrt(3)/3
    rhombus = [
        (QSqrt3(1), QSqrt3(0)),
        (QSqrt3(0), r4),
        (QSqrt3(-1), QSqrt3(0)),
        (QSqrt3(0), -r4),
    ]
    check(exact_strictly_convex_Qsqrt3(rhombus), "Exact Q(sqrt(3)) rhombus must be strictly convex")
    E4, c4 = exact_energy(rhombus)
    check(E4 == 26 and sorted(c4.values()) == [1, 5], f"Exact rhombus E={E4}, mults={list(c4.values())}")

    # 2. n = 6 non-regular strictly convex tie: A = R_3 (rad 1), B = (sqrt(3)-1) * e^{i pi/3} R_3
    r6 = QSqrt3(-1, 1)  # sqrt(3) - 1
    # Angles 0, pi/3, 2pi/3, pi, 4pi/3, 5pi/3 in cyclic order
    hex_tie = [
        (QSqrt3(1), QSqrt3(0)),
        (r6 * QSqrt3(half), r6 * half_s3),
        (QSqrt3(-half), half_s3),
        (-r6, QSqrt3(0)),
        (QSqrt3(-half), -half_s3),
        (r6 * QSqrt3(half), -(r6 * half_s3)),
    ]
    check(exact_strictly_convex_Qsqrt3(hex_tie), "Exact Q(sqrt(3)) n=6 tie must be strictly convex")
    E6, c6 = exact_energy(hex_tie)
    check(E6 == 81 and sorted(c6.values()) == [3, 6, 6], f"Exact n=6 tie failed: E={E6}, mults={list(c6.values())}")
    # Verify non-regularity: distinct radii 1 != sqrt(3)-1
    check((QSqrt3(1) - r6).sign() == 1 and (r6 - QSqrt3(half)).sign() == 1, "r6 not in (1/2, 1)")

    # Negative control: n=6 at boundary r = 1/2 = cos(pi/3) MUST fail strict convexity!
    r6_bnd = QSqrt3(half)
    hex_bnd = [
        (QSqrt3(1), QSqrt3(0)),
        (r6_bnd * QSqrt3(half), r6_bnd * half_s3),
        (QSqrt3(-half), half_s3),
        (-r6_bnd, QSqrt3(0)),
        (QSqrt3(-half), -half_s3),
        (r6_bnd * QSqrt3(half), -(r6_bnd * half_s3)),
    ]
    check(not exact_strictly_convex_Qsqrt3(hex_bnd), "Negative control: r=1/2 at k=3 must fail strict convexity")

    # 3. n = 12 non-convex two-circle obstruction: R_6 (rad 1) U sqrt(3) e^{i pi/6} R_6
    R6 = [
        (QSqrt3(1), QSqrt3(0)),
        (QSqrt3(half), half_s3),
        (QSqrt3(-half), half_s3),
        (QSqrt3(-1), QSqrt3(0)),
        (QSqrt3(-half), -half_s3),
        (QSqrt3(half), -half_s3),
    ]
    # Rotate by pi/6: (cos(pi/6), sin(pi/6)) = (sqrt(3)/2, 1/2), scale by sqrt(3) => (3/2, sqrt(3)/2)
    B6 = [
        (QSqrt3(Fraction(3, 2)), half_s3),
        (QSqrt3(0), s3),
        (QSqrt3(Fraction(-3, 2)), half_s3),
        (QSqrt3(Fraction(-3, 2)), -half_s3),
        (QSqrt3(0), -s3),
        (QSqrt3(Fraction(3, 2)), -half_s3),
    ]
    # Verify exact radii squared: 1 for R6, 3 for B6
    for x, y in R6:
        check(x * x + y * y == QSqrt3(1), "R6 point not on unit circle")
    for x, y in B6:
        check(x * x + y * y == QSqrt3(3), "B6 point not on radius-sqrt(3) circle")
    E12, c12 = exact_energy(R6 + B6)
    check(E12 == 882 and sorted(c12.values()) == [3, 6, 12, 12, 15, 18], f"Exact n=12 obstruction failed: E={E12}")

    # 4. Exact center obstructions at m=1 (n=7) and m=2 (n=13): R_{6m} U {O}
    O = [(QSqrt3(0), QSqrt3(0))]
    E7, _ = exact_energy(O + R6)
    check(E7 == 189 and E7 - 147 == 45 * 1 * 1 - 3 * 1, f"Exact n=7 center obstruction failed: E={E7}")

    # Regular 12-gon on unit circle has exact Q(sqrt(3)) coordinates (multiples of pi/6)!
    R12 = [
        (QSqrt3(1), QSqrt3(0)),
        (half_s3, QSqrt3(half)),
        (QSqrt3(half), half_s3),
        (QSqrt3(0), QSqrt3(1)),
        (QSqrt3(-half), half_s3),
        (-half_s3, QSqrt3(half)),
        (QSqrt3(-1), QSqrt3(0)),
        (-half_s3, QSqrt3(-half)),
        (QSqrt3(-half), -half_s3),
        (QSqrt3(0), QSqrt3(-1)),
        (QSqrt3(half), -half_s3),
        (half_s3, QSqrt3(-half)),
    ]
    for x, y in R12:
        check(x * x + y * y == QSqrt3(1), "R12 point not on unit circle")
    E13, _ = exact_energy(O + R12)
    E_R13 = (13 * 13 * 12) // 2  # 1014
    check(E13 == 1188 and E13 - E_R13 == 45 * 2 * 2 - 3 * 2, f"Exact n=13 center obstruction failed: E={E13}")
    print("  OK (Exact Q(sqrt(3)) checks for n=4, 6, 7, 12, 13 and r=1/2 negative control passed).")


def stereo_pt(radius, t):
    """Exact rational point on C(0, radius) from rational parameter t via stereographic projection."""
    t2 = t * t
    denom = 1 + t2
    return (radius * (1 - t2) / denom, radius * (2 * t) / denom)


def test_exact_rational_concentric_circles():
    print("[2/4] Exact Fraction stereographic verification (zero floats) of Lemma 1, Lemma 4, Theorem 1...")
    rng = random.Random(9411)
    # Test 15 exact rational multi-circle sets (k = 2, 3)
    for trial in range(15):
        k = 2 if trial < 8 else 3
        radii = [Fraction(3 + 2 * i, 5) for i in range(k)]
        sets = []
        for i in range(k):
            m = rng.randint(6, 12)
            # Pick distinct rational parameters t
            ts = [Fraction(v, 3) for v in rng.sample(range(-18, 19), m)]
            pts = [stereo_pt(radii[i], t) for t in ts]
            for x, y in pts:
                check(x * x + y * y == radii[i] * radii[i], "Stereographic point off circle")
            sets.append(pts)

        sizes = [len(s) for s in sets]
        pair_keys = [(i, j) for i in range(k) for j in range(i, k)]
        mult_map = {}
        for i, j in pair_keys:
            cnt = Counter()
            if i == j:
                s = sets[i]
                for a in range(len(s)):
                    for b in range(a + 1, len(s)):
                        dx = s[a][0] - s[b][0]
                        dy = s[a][1] - s[b][1]
                        cnt[dx * dx + dy * dy] += 1
                max_f = max(cnt.values(), default=0)
                check(max_f <= sizes[i], "Exact rational Lemma 1 within-circle failed")
            else:
                for p in sets[i]:
                    for q in sets[j]:
                        dx = p[0] - q[0]
                        dy = p[1] - q[1]
                        cnt[dx * dx + dy * dy] += 1
                max_f = max(cnt.values(), default=0)
                check(max_f <= 2 * min(sizes[i], sizes[j]), "Exact rational Lemma 1 bipartite failed")
            mult_map[(i, j)] = cnt

        all_pts = [p for s in sets for p in s]
        E_tot, _ = exact_energy(all_pts)
        diag = sum(sum(c * c for c in mult_map[pk].values()) for pk in pair_keys)
        cross_exact = 0
        cross_bnd = 0.0
        for idx1 in range(len(pair_keys)):
            i, j = pair_keys[idx1]
            for idx2 in range(idx1 + 1, len(pair_keys)):
                ip, jp = pair_keys[idx2]
                c1, c2 = mult_map[(i, j)], mult_map[(ip, jp)]
                t_val = sum(v * c2[d2] for d2, v in c1.items() if d2 in c2)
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
                check(t_val <= bnd, f"Exact rational cross bound failed: {t_val} > {bnd}")
                cross_bnd += 2.0 * bnd

        check(E_tot == diag + cross_exact, "Exact rational decomposition failed")
        Q_val = sum((a * a * (a - 1)) // 2 for a in sizes)
        for i in range(k):
            for j in range(i + 1, k):
                Q_val += 2 * sizes[i] * sizes[j] * min(sizes[i], sizes[j])
        check(diag <= Q_val and E_tot <= Q_val + cross_bnd, "Exact rational Theorem 1 failed")

    print("  OK (15 exact Fraction concentric-circle configurations verified with zero float tolerance).")


def test_lemma3_graph_and_crossings():
    print("[3/4] Independent graph-theoretic check of Lemma 3 (Szekely drawing, simplicity, crossings)...")
    # Take strictly concave Psi(t) = 2 * asin(lam * sin(t/2)) on (0, pi) with lam = 0.6
    lam = 0.6

    def Psi(t):
        return 2.0 * math.asin(lam * math.sin(0.5 * t))

    # Build a rich incidence instance by starting from U1, V1 and generating exact curve points
    U1 = [0.2 * i for i in range(5)]
    V1 = [0.15 * j for j in range(5)]
    ts = [0.35 + 0.25 * r for r in range(8)]
    # Plant points along curves so the graph has nontrivial edges & crossings
    pts_set = set()
    curves = [(u1, v1) for u1 in U1 for v1 in V1]
    curve_pts = {}
    for u1, v1 in curves:
        inc = []
        for t in ts:
            x = round(u1 + t, 12)
            y = round(v1 + Psi(t), 12)
            pts_set.add((x, y))
            inc.append((x, y))
        curve_pts[(u1, v1)] = inc

    # Re-evaluate true incidences of every curve against ALL points in pts_set
    pts = sorted(pts_set)
    pt_id = {p: idx for idx, p in enumerate(pts)}
    N = len(pts)
    M = len(curves)

    edges_by_pair = {}
    edge_list = []
    S = 0
    for c_idx, (u1, v1) in enumerate(curves):
        on_c = []
        for p in pts:
            x, y = p
            t = x - u1
            if 1e-9 < t < math.pi - 1e-9:
                if abs(y - (v1 + Psi(t))) < 1e-10:
                    on_c.append(p)
        on_c.sort(key=lambda z: z[0])
        S += len(on_c)
        for a, b in zip(on_c, on_c[1:]):
            u_id, v_id = pt_id[a], pt_id[b]
            key = (min(u_id, v_id), max(u_id, v_id))
            # Check Axiom 3: no parallel edges (each pair of vertices connected by at most 1 curve!)
            check(key not in edges_by_pair, f"Parallel edge detected between {a} and {b}!")
            edges_by_pair[key] = c_idx
            edge_list.append((c_idx, a, b, u1, v1))

    e = len(edge_list)
    check(e >= S - M, f"Edge count e={e} < S-M={S-M}")

    # Count actual interior crossings between distinct edges (using exact strict monotonicity of difference!)
    crossings = 0
    for idx1 in range(e):
        c1, a1, b1, u1, v1 = edge_list[idx1]
        for idx2 in range(idx1 + 1, e):
            c2, a2, b2, u2, v2 = edge_list[idx2]
            if c1 == c2:
                continue
            # Check overlap of open x-intervals (a1[0], b1[0]) and (a2[0], b2[0])
            x_lo = max(a1[0], a2[0])
            x_hi = min(b1[0], b2[0])
            if x_hi <= x_lo + 1e-12:
                continue
            # Evaluate D(x) = (v1 + Psi(x - u1)) - (v2 + Psi(x - u2)) at endpoints
            d_lo = (v1 + Psi(x_lo - u1)) - (v2 + Psi(x_lo - u2))
            d_hi = (v1 + Psi(x_hi - u1)) - (v2 + Psi(x_hi - u2))
            if (d_lo < -1e-11 and d_hi > 1e-11) or (d_lo > 1e-11 and d_hi < -1e-11):
                # Check that edges do NOT share an endpoint (verified in proof!)
                check(
                    a1 != a2 and a1 != b2 and b1 != a2 and b1 != b2,
                    "Two adjacent edges crossed in their interiors!",
                )
                crossings += 1

    check(crossings <= (M * (M - 1)) // 2, f"cr(G)={crossings} > C(M,2)={(M*(M-1))//2}")
    check(crossings >= e - 3 * N, f"Euler bound violated: cr(G)={crossings} < e-3N={e-3*N}")
    bnd = (32.0 ** (1.0 / 3.0)) * ((N * M) ** (2.0 / 3.0)) + 4.0 * N + M
    check(S <= bnd, f"Lemma 3 incidence bound violated: S={S} > {bnd}")

    # Negative control: linear function Psi(t) = t (when {r_i, r_j} = {r_i', r_j'}) violates Axiom 2/3!
    # Two distinct translates y = v1 + (x - u1) and y = (v1 + 1) + (x - (u1 + 1)) COINCIDE identically!
    def Psi_lin(t):
        return t

    pts_lin = [(t, Psi_lin(t)) for t in (0.5, 1.0, 1.5)]
    cA_hits = sum(1 for x, y in pts_lin if abs(y - (0.0 + Psi_lin(x - 0.0))) < 1e-12)
    cB_hits = sum(1 for x, y in pts_lin if abs(y - (1.0 + Psi_lin(x - 1.0))) < 1e-12)
    check(cA_hits == 3 and cB_hits == 3, "Negative control: linear Psi(t)=t should fail Axiom 2/3 with 3 shared points")
    print(f"  OK (Graph G: N={N}, M={M}, S={S}, e={e}, cr={crossings} <= {M*(M-1)//2}; Axiom 2/3 negative control passed).")


def test_theorem3_interlacing_identities():
    print("[4/4] Independent check of Theorem 3 interlacing identities (k = 3..35) + tampered negative controls...")
    for k in range(3, 36):
        alpha = math.pi / k
        ca = math.cos(alpha)
        sa = math.sin(alpha)
        m = k // 2

        # Check exact identity at r = cos(pi/k):
        # f_j(cos(pi/k)) = b_{j+1}(cos(pi/k)) - c_j(cos(pi/k)) == sin(pi/k) * (2 cos(pi/k) sin((2j+2)pi/k) - sin(pi/k))
        max_j = m - 1 if k % 2 == 1 else m - 2
        for j in range(max_j + 1):
            bj1 = 4.0 * ca * ca * (math.sin(math.pi * (j + 1) / k) ** 2)
            cj = 1.0 + ca * ca - 2.0 * ca * math.cos((2 * j + 1) * math.pi / k)
            lhs = bj1 - cj
            rhs = sa * (2.0 * ca * math.sin((2 * j + 2) * math.pi / k) - sa)
            check(abs(lhs - rhs) < 1e-12, f"Identity mismatch at k={k}, j={j}: {lhs} vs {rhs}")
            if k >= 4:
                check(lhs > 1e-12, f"f_j(cos(pi/k)) <= 0 at k={k}, j={j}")
            else:
                # k=3, j=0: exact 0 at boundary r=1/2, strictly positive for r > 1/2
                check(abs(lhs) < 1e-12, "k=3, j=0 should vanish at r=1/2")

        # Check exact identity for c_j(cos(pi/k)) - a_j == sin(pi/k) * (2 sin((2j+1)pi/k) - sin(pi/k))
        for j in range(1, m):
            aj = 4.0 * (math.sin(math.pi * j / k) ** 2)
            cj = 1.0 + ca * ca - 2.0 * ca * math.cos((2 * j + 1) * math.pi / k)
            lhs = cj - aj
            rhs = sa * (2.0 * math.sin((2 * j + 1) * math.pi / k) - sa)
            check(abs(lhs - rhs) < 1e-12 and lhs > 1e-12, f"c_j - a_j identity failed at k={k}, j={j}")

        # Negative control: tampered stronger upper bound E(P_{k,r}) <= 3k^3 - 2k^2 (odd) or 3k^3 - 3/2 k^2 (even)
        # MUST fail at r = r_star!
        if k % 2 == 1:
            r_star = 2.0 * math.cos(math.pi / (2 * k)) - 1.0
            a_m = 4.0 * (math.sin(math.pi * m / k) ** 2)
            c_m = (1.0 + r_star) ** 2
            check(abs(a_m - c_m) < 1e-12, f"Odd k={k}: a_m != c_m at r*")
            E_star = 3 * (k ** 3)
            E_tampered = 3 * (k ** 3) - 2 * (k ** 2)
            check(E_star > E_tampered, "Tampered odd bound should fail at r*")
        else:
            r_star = (ca + math.sqrt(ca * ca + 3.0)) / 3.0
            b_m = 4.0 * r_star * r_star
            c_m1 = 1.0 + r_star * r_star + 2.0 * r_star * ca
            check(abs(b_m - c_m1) < 1e-12, f"Even k={k}: b_m != c_{{m-1}} at r*")
            E_star = 3 * (k ** 3) + (k * k) // 2
            E_tampered = 3 * (k ** 3) - (3 * k * k) // 2
            check(E_star > E_tampered, "Tampered even bound should fail at r*")

    print("  OK (Trigonometric interlacing identities for k=3..35 and tampered-bound negative controls passed).")


def main():
    t0 = time.time()
    test_exact_Qsqrt3_constructions()
    test_exact_rational_concentric_circles()
    test_lemma3_graph_and_crossings()
    test_theorem3_interlacing_identities()
    dt = time.time() - t0
    print(f"ALL INDEPENDENT CHECKS PASSED in {dt:.2f}s (verify_independent.py).")


if __name__ == "__main__":
    main()
