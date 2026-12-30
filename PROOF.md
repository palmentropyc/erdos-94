# Erdős Problem #94: Concentric-Circle Distance Energy, Strict Erdős–Fishburn Bounds, and Exact $D_k$-Symmetric Classification

## 1. Problem Statement and Status

For a finite planar point set $P \subset \mathbb{R}^2$ of cardinality $n = |P|$ and any real number $u > 0$, let
$$f_P(u) := \bigl|\bigl\{\{p, q\} \subset P : \|p - q\| = u\bigr\}\bigr|$$
denote the multiplicity of the distance $u$, and define the **distance energy** (sum of squared distance multiplicities)
$$E(P) := \sum_{u > 0} f_P(u)^2.$$
Let $R_n \subset \mathbb{R}^2$ denote the vertex set of a regular $n$-gon ($n \ge 3$). Its exact distance energy (OEIS A387858) is
$$E(R_n) = \begin{cases} \dfrac{n^2(n-1)}{2}, & n \text{ odd}, \\[6pt] \dfrac{n^2(2n-3)}{4}, & n \text{ even}, \end{cases}$$
which satisfies $E(R_n) \ge \frac{1}{2} n^3 - \frac{3}{4} n^2$ for every integer $n \ge 3$ (and likewise for $n \in \{1, 2\}$ with $R_n := \{e^{2\pi i j/n} : 0 \le j < n\}$).

**Status of the printed problem.** Erdős Problem #94 asks whether every set $P \subset \mathbb{R}^2$ of $n$ points in convex position satisfies $E(P) \ll n^3$. This printed cubic upper bound was **already solved** by Lefmann and Thiele (1995) under the weaker assumption that no three points are collinear (yielding $E(P) \le \frac{3}{4} n^2(n-1)$), and a Lean 4 formalization of the cubic bound was completed in 2026 (`plby/lean-proofs`, crediting Fishburn, Lefmann, Thiele, and Ding).

**The open conjecture addressed here.** Erdős and Fishburn further conjectured (formalized as the open variant `Erdos94.erdos_94.variants.regular_ngon` in Google DeepMind's *Formal Conjectures*) that among all $n$-point sets in convex position, $E(P) \le E(R_n)$ for all sufficiently large $n$.

**Prior partial results on the Erdős–Fishburn conjecture.**
- **Pach and de Zeeuw (2014/2017)** proved that on algebraic curves of bounded degree, bipartite and single-curve distance quadruples are $O(n^{8/3})$ *except* for parallel lines, orthogonal lines, and **concentric circles**—making concentric circles the unique bounded-degree algebraic-curve family in convex position where $E(P)$ attains the $\Theta(n^3)$ scale.
- **Yi Yu (Zenodo 24767540, 3 December 2026, not peer reviewed)** proved $E(P) \le E(R_n)$ for all concyclic sets ($k = 1$ circle) and for sets obtained by adjoining at most $\lambda m$ points ($0 < \lambda < 1 + \sqrt{7}$, $m$ sufficiently large) to a regular $m$-gon without its center and with no three collinear added points.
- **Iban Ameztoy (MathMining submission `6ftxsh`, 28 December 2026, verified)** proved the first non-regular concyclic gap: for $n \ge 3$ non-regular concyclic points, $2 E(P) \le n(n-1)^2$, with equality if and only if $n$ is even and $P$ is a rotated regular $(n+1)$-gon with one vertex removed.

The present work resolves the **multi-circle concentric regime** ($k \ge 2$ concentric circles of distinct positive radii), establishing:
1. A completely self-contained universal upper bound on $E(P)$ for arbitrary point sets on $k$ concentric circles (no convexity and no symmetry assumed) with an explicit $O_k(n^{8/3})$ cross-term bound (Theorem 1).
2. The exact cubic extremal law (sharp for balanced $k$-circle configurations for every $k \ge 1$ and for unbalanced 2-circle splits with $a \mid b$) and an explicit strict Erdős–Fishburn bound $E(P) < E(R_n)$ whenever enough points lie off the largest circle (Theorem 2).
3. An exact, all-$k$ ($k \ge 3$) two-value classification of $E(P)$ for all strictly convex $D_k$-symmetric $2k$-gons on two concentric circles—proving $E(P) < E(R_{2k})$ for every $k \ge 4$ ($n \ge 8$) and exhibiting a non-regular strictly convex hexagon ($k = 3, n = 6$) that ties the regular hexagon with $E = 81 = E(R_6)$—alongside explicit obstructions demonstrating the necessity of positive radii and of the small-circle threshold without convexity (Theorem 3).

Every theorem and lemma below is **proved by hand**; independent Python verification scripts (`verify_all.py` and `verify_independent.py`) confirm all algebraic identities, exact constructions, obstructions, and bounds at tested scales.

---

## 2. Main Theorems

Let $k \ge 1$, let $O \in \mathbb{R}^2$, and let $0 < r_1 < r_2 < \dots < r_k$ be $k$ distinct positive radii. Let $P = \bigsqcup_{i=1}^k A_i$ with $A_i \subset C(O, r_i) := \{x \in \mathbb{R}^2 : \|x - O\| = r_i\}$ and $a_i := |A_i| \ge 0$, $\sum_{i=1}^k a_i = n$. Write $a_{(1)} \ge a_{(2)} \ge \dots \ge a_{(k)} \ge 0$ for the sizes $a_1, \dots, a_k$ sorted in non-increasing order, and define
$$Q(a_1, \dots, a_k) := \frac{1}{2} \sum_{i=1}^k a_i^2(a_i - 1) + 2 \sum_{1 \le i < j \le k} a_i a_j \min(a_i, a_j),$$
$$Q_0(a_1, \dots, a_k) := \frac{1}{2} \sum_{i=1}^k a_i^3 + 2 \sum_{1 \le i < j \le k} a_i a_j \min(a_i, a_j) = \frac{1}{2} \sum_{i=1}^k a_{(i)}^3 + 2 \sum_{1 \le i < j \le k} a_{(i)} a_{(j)}^2.$$

### Theorem 1 (Universal Concentric-Circle Energy Decomposition and Explicit $O_k(n^{8/3})$ Cross Bound)
*(Proved by hand.)* For every $k \ge 1$, every $0 < r_1 < \dots < r_k$, and every finite $P = \bigsqcup_{i=1}^k A_i$ with $A_i \subset C(O, r_i)$ and $|A_i| = a_i$ (without assuming convexity or symmetry),
$$E(P) \le Q(a_1, \dots, a_k) + R(a_1, \dots, a_k),$$
where
$$R(a_1, \dots, a_k) := 2 \sum_{1 \le i < i' \le k} \Bigl(8 (a_i a_{i'})^{4/3} + 9 a_i a_{i'}\Bigr) + 2 \sum_{i=1}^k \sum_{1 \le i' < j' \le k} \Bigl(32 a_i^{4/3} (a_{i'} a_{j'})^{2/3} + 16 a_i(a_{i'} + a_{j'}) + 5 a_i \min(a_{i'}, a_{j'})\Bigr)$$
$$\qquad + 2 \sum_{\substack{1 \le i < j \le k,\; 1 \le i' < j' \le k \\ (i, j) <_{\mathrm{lex}} (i', j')}} \Bigl(64 (a_i a_j a_{i'} a_{j'})^{2/3} + 16 (a_i + a_j)(a_{i'} + a_{j'}) + 12 \min(a_i, a_j)\min(a_{i'}, a_{j'})\Bigr).$$
In particular, for every $k \ge 2$,
$$E(P) \le Q(a_1, \dots, a_k) + 16 \left(\sum_{i=1}^k a_i^{2/3}\right)^4 - 16 a_{(1)}^{8/3} + 65 (k - 1)^2 n^2 \le Q(a_1, \dots, a_k) + 16 k^{4/3} n^{8/3} + 65 (k - 1)^2 n^2.$$

### Theorem 2 (Sharp Cubic Extremal Law and Strict Erdős–Fishburn Bound on $k$ Concentric Circles)
*(Proved by hand.)* Let $P = \bigsqcup_{i=1}^k A_i$ ($k \ge 2$, $0 < r_1 < \dots < r_k$, $n := \sum_{i=1}^k a_i \ge 1$), let $a_{(1)} = \max_i a_i = \alpha n$, and let $s := n - a_{(1)}$ be the number of points outside the most populated circle.

1. **Exact cubic envelope.**
   - If $\alpha \le \frac{1}{2}$, then
     $$Q_0(a_1, \dots, a_k) \le \alpha\left(1 - \frac{\alpha}{2}\right) n^3 \le \frac{3}{8} n^3,$$
     with equality in the first inequality if and only if all nonzero $a_i$ equal $\alpha n$ (so $\alpha = 1/m$ for some integer $m \ge 2$), and equality in $\frac{3}{8} n^3$ if and only if $a_{(1)} = a_{(2)} = n/2$ and $a_{(3)} = \dots = a_{(k)} = 0$.
   - If $\alpha \ge \frac{1}{2}$ (so $s \le n/2$), then
     $$\frac{1}{2} n^3 - Q_0(a_1, \dots, a_k) \ge \frac{1}{2} s (n - s)(3n - 4s) \ge \frac{1}{4} s n^2.$$

2. **Asymptotic sharpness.**
   - For every $k \ge 2$ and balanced sizes $a_1 = \dots = a_k = m$ ($n = km$, so $\alpha = 1/k$), Theorem 1 and part (1) yield
     $$E(P) \le \frac{2k - 1}{2k^2} n^3 + O_k(n^{8/3}),$$
     and $k$ aligned concentric regular $m$-gons ($A_i = \{r_i e^{2\pi i j/m} : 0 \le j < m\}$) of distinct positive radii satisfy $E(P) \ge \frac{2k - 1}{2k^2} n^3 - O_k(n^2)$ (for $k = 2$, rotating $A_2$ by $\pi/m$ with $\cos(\pi/m) < r_1/r_2 < 1$ attains the same bound in **strictly convex position**).
   - For $k = 2$ and every integer $q \ge 1$ with $b = q a$ ($n = (q+1)a$, $\gamma := a/n = \frac{1}{q+1}$), placing aligned regular polygons $A_1 = \{r_1 e^{2\pi i j/a} : 0 \le j < a\} \subset C(O, r_1)$ and $A_2 = \{r_2 e^{2\pi i j/(qa)} : 0 \le j < qa\} \subset C(O, r_2)$ yields $E(P) \ge \bigl(\frac{1}{2} - \frac{3}{2}\gamma + \frac{7}{2}\gamma^2 - 2\gamma^3\bigr) n^3 - O(n^2)$, matching the upper bound $Q_0(a, b) = \bigl(\frac{1}{2} - \frac{3}{2}\gamma + \frac{7}{2}\gamma^2 - 2\gamma^3\bigr) n^3$ to leading order.

3. **Strict Erdős–Fishburn bound (without convexity or symmetry).**
   - For **$k = 2$** concentric circles of distinct positive radii $0 < r_1 < r_2$: whenever $\min(|A_1|, |A_2|) \ge 145^3 = 3{,}048{,}625$, we have
     $$E(P) < E(R_n).$$
   - For **any $k \ge 2$** concentric circles of distinct positive radii $0 < r_1 < \dots < r_k$: whenever $s = n - \max_i |A_i| \ge 961^3 (k - 1)^4$, we have
     $$E(P) < E(R_n).$$

### Theorem 3 (Exact All-$k$ Classification of Strictly Convex $D_k$-Symmetric Two-Circle $2k$-Gons and Obstructions)
*(Proved by hand.)* For $k \ge 2$ and $r > 0$, define the $2k$-point set on $C(0, 1) \cup C(0, r)$ by
$$P_{k, r} := \bigl\{e^{2\pi i j / k} : 0 \le j < k\bigr\} \;\cup\; \bigl\{r e^{(2j+1)\pi i / k} : 0 \le j < k\bigr\}.$$

1. **Convexity criterion.** For $k \ge 2$ and $0 < r < 1$, $P_{k, r}$ is in strictly convex position if and only if $\cos(\pi/k) < r < 1$.
2. **Exact two-value energy law for all $k \ge 3$.** For every $k \ge 3$ and every $r \in (\cos(\pi/k), 1)$:
   - If $k$ is **odd**, then
     $$E(P_{k, r}) = \begin{cases} 3 k^3, & r = r_*(k) := 2\cos\!\left(\dfrac{\pi}{2k}\right) - 1, \\[6pt] 3 k^3 - 2 k^2, & r \in \bigl(\cos(\pi/k),\, 1\bigr) \setminus \{r_*(k)\}. \end{cases}$$
   - If $k$ is **even**, then
     $$E(P_{k, r}) = \begin{cases} 3 k^3 + \dfrac{1}{2} k^2, & r = r_*(k) := \dfrac{\cos(\pi/k) + \sqrt{\cos^2(\pi/k) + 3}}{3}, \\[10pt] 3 k^3 - \dfrac{3}{2} k^2, & r \in \bigl(\cos(\pi/k),\, 1\bigr) \setminus \{r_*(k)\}. \end{cases}$$
   Consequently:
   - At $k = 2$ ($n = 4$), $P_{2, 1/\sqrt{3}}$ is a strictly convex $60^\circ$ rhombus with $E(P_{2, 1/\sqrt{3}}) = 26 > 20 = E(R_4)$.
   - At $k = 3$ ($n = 6$), $P_{3, \sqrt{3}-1}$ is a **non-regular strictly convex hexagon** attaining $E(P_{3, \sqrt{3}-1}) = 81 = E(R_6)$ (while every other $r \in (1/2, 1)$ gives $63 < 81$).
   - For **every $k \ge 4$** ($n = 2k \ge 8$) and every $r \in (\cos(\pi/k), 1)$, $E(P_{k, r}) < E(R_{2k}) = 4 k^3 - 3 k^2$.
3. **Necessity of hypotheses in Theorem 2(3).**
   - *Positivity of radii ($r_1 > 0$) is necessary:* for every integer $m \ge 1$, adjoining the center $O$ ($r_1 = 0$) to $R_{6m} \subset C(O, 1)$ yields $n = 6m + 1$ points with $E(R_{6m} \cup \{O\}) - E(R_{6m+1}) = 45 m^2 - 3m > 0$.
   - *Without convexity, the threshold $a_0$ for $k = 2$ must satisfy $a_0 \ge 7$:* for $k = 6$ ($n = 12$, $a = b = 6$) and $r = \sqrt{3}$ (non-convex, since $1 < \sqrt{3}\cos(\pi/6) = 3/2$), $E(P_{6, \sqrt{3}}) = 882 > 756 = E(R_{12})$.

---

## 3. Complete Proofs

### 3.1. Proof of Lemma 1 (Within-Circle and Single-Pair Between-Circle Energy Bounds)

For each $1 \le i \le k$ and $u > 0$, let $f_{ii}(u) := |\{\{p, q\} \subset A_i : \|p - q\| = u\}|$. For each $1 \le i < j \le k$ and $u > 0$, let $f_{ij}(u) := |\{(p, q) \in A_i \times A_j : \|p - q\| = u\}|$. Since the $k$ circles are pairwise disjoint ($0 < r_1 < \dots < r_k$), every unordered pair in $P$ lies in a unique type $(i, j)$ with $1 \le i \le j \le k$, so
$$f_P(u) = \sum_{1 \le i \le j \le k} f_{ij}(u) \qquad (u > 0).$$

**Lemma 1.** *(a)* For every $1 \le i \le k$ and $u > 0$, $f_{ii}(u) \le a_i$, and hence $E(A_i) := \sum_{u > 0} f_{ii}(u)^2 \le \frac{1}{2} a_i^2(a_i - 1)$. *(b)* For every $1 \le i < j \le k$ and $u > 0$, $f_{ij}(u) \le 2\min(a_i, a_j)$, and hence $E(A_i, A_j) := \sum_{u > 0} f_{ij}(u)^2 \le 2 a_i a_j \min(a_i, a_j)$.

*Proof.*
(a) Fix $p \in A_i$ and $u > 0$. Because $r_i > 0$, we have $p \ne O$, so the circles $C(p, u)$ and $C(O, r_i)$ have distinct centers and intersect in at most $2$ points. Hence $|\{q \in A_i : \|p - q\| = u\}| \le 2$. Summing over all $p \in A_i$ counts every unordered pair at distance $u$ twice, giving $2 f_{ii}(u) \le 2 a_i$, i.e., $f_{ii}(u) \le a_i$. Since $\sum_{u > 0} f_{ii}(u) = \binom{a_i}{2} = \frac{1}{2} a_i(a_i - 1)$, we obtain
$$\sum_{u > 0} f_{ii}(u)^2 \le a_i \sum_{u > 0} f_{ii}(u) = \frac{1}{2} a_i^2(a_i - 1).$$
(If $a_i = 0$, both sides equal $0$.)

(b) Fix $1 \le i < j \le k$ and $u > 0$. For each $p \in A_i$, since $r_i > 0$ we have $p \ne O$, so $C(p, u)$ and $C(O, r_j)$ have distinct centers and intersect in at most $2$ points. Summing over $p \in A_i$ gives $f_{ij}(u) \le 2 a_i$. Symmetrically, since $r_j > 0$, summing over $q \in A_j$ gives $f_{ij}(u) \le 2 a_j$. Thus $f_{ij}(u) \le 2 \min(a_i, a_j)$ for every $u > 0$. Since $\sum_{u > 0} f_{ij}(u) = a_i a_j$, we conclude
$$\sum_{u > 0} f_{ij}(u)^2 \le 2 \min(a_i, a_j) \sum_{u > 0} f_{ij}(u) = 2 a_i a_j \min(a_i, a_j). \qquad \square$$

---

### 3.2. Proof of Lemma 2 (Palindromic Inflection Bound for the Angle-Transfer Map)

**Lemma 2.** Let $r_i, r_j, r_{i'}, r_{j'} > 0$ be positive real numbers such that $\{r_i, r_j\} \ne \{r_{i'}, r_{j'}\}$ as multisets. Define
$$c := \frac{r_{i'}^2 + r_{j'}^2 - r_i^2 - r_j^2}{2 r_{i'} r_{j'}}, \qquad \lambda := \frac{r_i r_j}{r_{i'} r_{j'}} > 0.$$
Then:
1. $(c, \lambda) \ne (0, 1)$.
2. The open domain $I_{\mathrm{dom}} := \{\theta \in (0, \pi) : -1 < c + \lambda \cos\theta < 1\}$ is a single (possibly empty) open interval, and on $I_{\mathrm{dom}}$ the function $\Psi(\theta) := \arccos(c + \lambda \cos\theta) \in (0, \pi)$ is $C^\infty$ with
   $$\Psi'(\theta) = \frac{\lambda \sin\theta}{\sqrt{1 - (c + \lambda \cos\theta)^2}} > 0, \qquad \Psi''(\theta) = \frac{\lambda\, P(\cos\theta)}{\bigl(1 - (c + \lambda \cos\theta)^2\bigr)^{3/2}},$$
   where $P(x) := -\lambda c\, x^2 + (1 - c^2 - \lambda^2) x - \lambda c$.
3. $P(\cos\theta)$ has **at most one** zero in $(0, \pi)$. Moreover, if $r_i = r_j$ and $r_{i'} = r_{j'}$ (with $r_i \ne r_{i'}$), then $P(\cos\theta)$ has **zero** zeros in $(0, \pi)$.
4. Consequently, removing the at most one point $\theta_* \in I_{\mathrm{dom}}$ where $P(\cos\theta_*) = 0$ partitions $I_{\mathrm{dom}} \setminus \{\theta_*\}$ into at most $2$ open intervals (at most $1$ when $r_i = r_j$ and $r_{i'} = r_{j'}$), on each of which $\Psi''$ is strictly positive everywhere or strictly negative everywhere.

*Proof.*
(1) If $c = 0$ and $\lambda = 1$, then $r_i^2 + r_j^2 = r_{i'}^2 + r_{j'}^2$ and $r_i r_j = r_{i'} r_{j'}$. Hence the monic quadratics $(t - r_i^2)(t - r_j^2)$ and $(t - r_{i'}^2)(t - r_{j'}^2)$ coincide identically, so $\{r_i^2, r_j^2\} = \{r_{i'}^2, r_{j'}^2\}$ as multisets. Since all radii are positive, $\{r_i, r_j\} = \{r_{i'}, r_{j'}\}$, contradicting the hypothesis.

(2) Because $\cos : (0, \pi) \to (-1, 1)$ is strictly decreasing and $\lambda > 0$, the set $I_{\mathrm{dom}}$ is the preimage of $(-1, 1)$ under the strictly decreasing map $\theta \mapsto c + \lambda \cos\theta$, hence a single open interval (possibly empty). Setting $y(\theta) := c + \lambda \cos\theta \in (-1, 1)$, we have $y' = -\lambda \sin\theta$, so $\Psi'(\theta) = -y' / (1 - y^2)^{1/2} = \lambda \sin\theta / (1 - y^2)^{1/2} > 0$, and
$$\Psi''(\theta) = \frac{\lambda \cos\theta (1 - y^2) - \lambda \sin\theta \cdot (-y y')}{(1 - y^2)^{3/2}} = \frac{\lambda \bigl[\cos\theta(1 - y^2) - \lambda y \sin^2\theta\bigr]}{(1 - y^2)^{3/2}}.$$
Writing $x = \cos\theta$ and $\sin^2\theta = 1 - x^2$, the bracket expands as
$$x\bigl(1 - c^2 - 2\lambda c x - \lambda^2 x^2\bigr) - \lambda(c + \lambda x)(1 - x^2) = -\lambda c\, x^2 + (1 - c^2 - \lambda^2) x - \lambda c = P(x).$$

(3) Since $\cos : (0, \pi) \to (-1, 1)$ is a bijection, the zeros of $P(\cos\theta)$ in $(0, \pi)$ correspond bijectively to the roots of $P(x)$ in $(-1, 1)$.
- If $c = 0$, then by (1) and $\lambda > 0$ we have $\lambda \ne 1$, so $P(x) = (1 - \lambda^2) x$ has the unique root $x = 0$ in $(-1, 1)$ ($\theta = \pi/2$).
- If $c \ne 0$, then $-\lambda c \ne 0$, so $P$ is a genuine quadratic polynomial with $P(0) = -\lambda c \ne 0$ (hence $0$ is not a root). By Vieta's formula, the product of the two complex roots $x_1, x_2$ of $P$ is $(-\lambda c)/(-\lambda c) = 1$. If $P$ has a real root $x_1 \in (-1, 1)$, then $x_1 \ne 0$ and the other root is $x_2 = 1/x_1$, which satisfies $|x_2| > 1$ and hence $x_2 \notin (-1, 1)$. Thus at most one root of $P$ lies in $(-1, 1)$.
- If $r_i = r_j$ and $r_{i'} = r_{j'}$ with $r_i \ne r_{i'}$, then $\lambda = (r_i/r_{i'})^2 \ne 1$ and $c = (2 r_{i'}^2 - 2 r_i^2)/(2 r_{i'}^2) = 1 - \lambda \ne 0$. Then $1 - c^2 - \lambda^2 = 1 - (1 - 2\lambda + \lambda^2) - \lambda^2 = 2\lambda(1 - \lambda) = 2\lambda c$, so $P(x) = -\lambda c (x^2 - 2x + 1) = -\lambda c (x - 1)^2$, which is nonzero for all $x \in (-1, 1)$.

(4) Follows immediately from (2) and (3) by continuity of $\Psi''$. $\square$

---

### 3.3. Proof of Lemma 3 (Self-Contained Crossing-Number Incidence Bound)

**Lemma 3.** Let $I = (t_{\min}, t_{\max}) \subset \mathbb{R}$ be a nonempty open interval and $\Psi : I \to \mathbb{R}$ be $C^2$ such that either $\Psi''(t) > 0$ for all $t \in I$ or $\Psi''(t) < 0$ for all $t \in I$. Let $U_1, U_2, V_1, V_2 \subset \mathbb{R}$ be finite sets, and let
$$S := \bigl|\bigl\{(u_1, u_2, v_1, v_2) \in U_1 \times U_2 \times V_1 \times V_2 : u_2 - u_1 \in I,\; v_2 - v_1 = \Psi(u_2 - u_1)\bigr\}\bigr|.$$
Then
$$S \le 32^{1/3} \bigl(|U_1| |U_2| |V_1| |V_2|\bigr)^{2/3} + \min\Bigl(4 |U_2| |V_2| + |U_1| |V_1|,\; 4 |U_1| |V_1| + |U_2| |V_2|\Bigr).$$

*Proof.* If $N = 0$ or $M = 0$ (where $N := |U_2||V_2|$ and $M := |U_1||V_1|$), then $S = 0$ and the bound holds trivially; assume henceforth that $N \ge 1$ and $M \ge 1$. We first prove the bound $S \le 32^{1/3}(|U_1||U_2||V_1||V_2|)^{2/3} + 4|U_2||V_2| + |U_1||V_1|$ via Székely's crossing-number argument. Define the planar point set $\mathcal{P} := U_2 \times V_2$ of size $N := |U_2||V_2|$, and for each $(u_1, v_1) \in U_1 \times V_1$ define the open Jordan arc
$$\gamma_{u_1, v_1} := \bigl\{(x, y) \in \mathbb{R}^2 : x \in (u_1 + t_{\min},\, u_1 + t_{\max}),\; y = v_1 + \Psi(x - u_1)\bigr\}.$$
Let $\mathcal{C} := \{\gamma_{u_1, v_1} : (u_1, v_1) \in U_1 \times V_1\}$. Clearly $|\mathcal{C}| \le M := |U_1||V_1|$ (in fact $|\mathcal{C}| = M$, as verified below), and $S$ equals the number of point–curve incidences $\sum_{\gamma \in \mathcal{C}} |\mathcal{P} \cap \gamma|$.

*Claim A (At most one intersection per pair of curves).* Any two distinct pairs $(u_1, v_1) \ne (u_1', v_1')$ satisfy $|\gamma_{u_1, v_1} \cap \gamma_{u_1', v_1'}| \le 1$.
*Proof of Claim A.* If $u_1 = u_1'$, then $v_1 \ne v_1'$ and the two graphs are vertically shifted copies of the same function, so their intersection is empty. If $u_1 \ne u_1'$, assume without loss of generality $u_1 < u_1'$. On the open intersection $J := (u_1 + t_{\min}, u_1 + t_{\max}) \cap (u_1' + t_{\min}, u_1' + t_{\max})$, consider $D(x) := \Psi(x - u_1) - \Psi(x - u_1')$. For every $x \in J$, both $x - u_1 > x - u_1'$ lie in $I$; since $\Psi''$ has constant strict sign on $I$, $\Psi'$ is strictly monotone on $I$, so $D'(x) = \Psi'(x - u_1) - \Psi'(x - u_1')$ has constant strict sign on $J$. Thus $D(x) = v_1' - v_1$ has at most one solution in $J$.

*Claim B (At most one curve through any two points).* For any two distinct points $(x, y) \ne (x', y')$ in $\mathbb{R}^2$, at most one $(u_1, v_1)$ satisfies $(x, y), (x', y') \in \gamma_{u_1, v_1}$.
*Proof of Claim B.* If $x = x'$, then $y \ne y'$ and no graph of a function can pass through both points. If $x \ne x'$, assume $x < x'$. Any $(u_1, v_1)$ with both points on $\gamma_{u_1, v_1}$ satisfies $u_1 \in K := (x' - t_{\max}, x - t_{\min})$ and $H(u_1) := \Psi(x' - u_1) - \Psi(x - u_1) = y' - y$. For $u_1 \in K$, both $x' - u_1 > x - u_1$ lie in $I$, so $H'(u_1) = -\Psi'(x' - u_1) + \Psi'(x - u_1)$ has constant strict sign on $K$. Hence $u_1$ is uniquely determined, and then $v_1 = y - \Psi(x - u_1)$ is uniquely determined.

Now form a topological drawing of a graph $G = (\mathcal{P}, E)$ on $N$ vertices as follows: for each $\gamma \in \mathcal{C}$ with $k_\gamma := |\mathcal{P} \cap \gamma| \ge 2$, order the points of $\mathcal{P} \cap \gamma$ by increasing $x$-coordinate and connect each consecutive pair by the subarc of $\gamma$ between them.
- By Claim B, no two distinct curves connect the same pair of vertices, so $G$ is a **simple graph** (no self-loops, no parallel edges).
- Because edges connect consecutive points along each $\gamma$, no edge passes through a non-incident vertex in its interior, and two edges belonging to the same curve $\gamma$ are disjoint in their interiors.
- By Claim A, two edges belonging to distinct curves $\gamma \ne \gamma'$ share at most one point in total. In particular: (i) two edges sharing an endpoint never cross in their interiors (their curves already meet at that endpoint), so **every crossing occurs between two vertex-disjoint edges**; and (ii) all edges along $\gamma$ and all edges along $\gamma'$ together contribute at most $1$ crossing. Thus the number of edge-pair crossings $\operatorname{cr}(G)$ in this drawing satisfies
  $$\operatorname{cr}(G) \le \binom{M}{2} < \frac{M^2}{2}.$$
- The number of edges is $e := |E| = \sum_{\gamma : k_\gamma \ge 1} (k_\gamma - 1) \ge S - M$.

We now apply the Crossing Number Lemma (proved from scratch): for any simple graph $H$ on $v$ vertices with $e_H$ edges drawn with $\operatorname{cr}(H)$ crossings, deleting one edge from each crossing pair leaves a simple planar graph on $v$ vertices with at least $e_H - \operatorname{cr}(H)$ edges. By Euler's formula, a simple planar graph on $v \ge 3$ vertices has at most $3v - 6 < 3v$ edges (and trivially $e_H \le \binom{v}{2} \le 3v$ for $v \le 2$), whence $\operatorname{cr}(H) \ge e_H - 3v$. Fix any $p \in (0, 1]$ and form a random induced subgraph $G_p$ by retaining each vertex of $G$ independently with probability $p$ (with the restricted drawing). Then $\mathbb{E}[|V(G_p)|] = p N$, $\mathbb{E}[|E(G_p)|] = p^2 e$, and because every crossing of $G$ involves $4$ distinct endpoints, $\mathbb{E}[\operatorname{cr}(G_p)] = p^4 \operatorname{cr}(G)$. Taking expectations of $\operatorname{cr}(G_p) \ge |E(G_p)| - 3|V(G_p)|$ yields $p^4 \operatorname{cr}(G) \ge p^2 e - 3 p N$.

If $e \ge 4N$, setting $p := 4N/e \in (0, 1]$ gives
$$\frac{M^2}{2} > \operatorname{cr}(G) \ge \frac{e}{p^2} - \frac{3N}{p^3} = \frac{e^3}{16 N^2} - \frac{3 e^3}{64 N^2} = \frac{e^3}{64 N^2},$$
so $e^3 < 32 N^2 M^2$, i.e., $e < 32^{1/3}(NM)^{2/3}$. In both cases ($e < 4N$ and $e \ge 4N$), we have $e \le 32^{1/3}(NM)^{2/3} + 4N$, and hence
$$S \le e + M \le 32^{1/3}\bigl(|U_1||U_2||V_1||V_2|\bigr)^{2/3} + 4|U_2||V_2| + |U_1||V_1|.$$
Finally, observing that $(u_1, u_2, v_1, v_2) \mapsto (-u_2, -u_1, -v_2, -v_1)$ is a bijection between solutions of $v_2 - v_1 = \Psi(u_2 - u_1)$ on $U_1 \times U_2 \times V_1 \times V_2$ and solutions of $(-v_1) - (-v_2) = \Psi((-u_1) - (-u_2))$ on $(-U_2) \times (-U_1) \times (-V_2) \times (-V_1)$, applying the same bound to the negated sets gives $S \le 32^{1/3}(|U_1||U_2||V_1||V_2|)^{2/3} + 4|U_1||V_1| + |U_2||V_2|$. Taking the minimum completes the proof. $\square$

---

### 3.4. Proof of Lemma 4 and Theorem 1

For each $1 \le i \le k$, translate $O$ to the origin and parametrize $A_i = \{r_i e^{i\alpha} : \alpha \in \Theta_i\}$ with $\Theta_i \subset [0, 2\pi)$ and $|\Theta_i| = a_i$. For real $x$, write $\operatorname{mod}_{2\pi}(x) \in [0, 2\pi)$ for the unique representative modulo $2\pi$.

**Sub-lemma (Oriented circular incidence bound).** Let $U_1, U_2, V_1, V_2 \subset [0, 2\pi)$ have sizes $m_1, m_2, n_1, n_2$, and let $\Psi : I \to (0, \pi)$ be $C^2$ with constant strict sign of $\Psi''$ on an open interval $I \subseteq (0, \pi)$. Then
$$S_{\circ}(U_1, U_2; V_1, V_2; \Psi, I) := \bigl|\bigl\{(u_1, u_2, v_1, v_2) \in U_1 \times U_2 \times V_1 \times V_2 : \theta := \operatorname{mod}_{2\pi}(u_2 - u_1) \in I,\; \operatorname{mod}_{2\pi}(v_2 - v_1) = \Psi(\theta)\bigr\}\bigr|$$
satisfies
$$S_{\circ} \le 8 (m_1 m_2 n_1 n_2)^{2/3} + 4 (m_1 n_1 + m_2 n_2).$$

*Proof.* Set $\widetilde{U}_2 := U_2 \cup (U_2 + 2\pi)$ (size $2 m_2$) and $\widetilde{V}_2 := V_2 \cup (V_2 + 2\pi)$ (size $2 n_2$). For $u_1, u_2 \in [0, 2\pi)$, $\operatorname{mod}_{2\pi}(u_2 - u_1) \in (0, \pi)$ holds if and only if either $u_2 - u_1 \in (0, \pi)$ or $(u_2 + 2\pi) - u_1 \in (0, \pi)$, and these two cases are mutually exclusive because their difference is $2\pi > \pi$. The same holds for $v_1, v_2$. Hence $S_\circ$ equals the count in Lemma 3 on $U_1 \times \widetilde{U}_2 \times V_1 \times \widetilde{V}_2$. Choosing the second branch $4|U_1||V_1| + |\widetilde{U}_2||\widetilde{V}_2|$ of the minimum in Lemma 3 gives
$$S_\circ \le 32^{1/3}\bigl(m_1 (2m_2) n_1 (2n_2)\bigr)^{2/3} + 4 m_1 n_1 + (2m_2)(2n_2) = (32 \cdot 16)^{1/3}(m_1 m_2 n_1 n_2)^{2/3} + 4(m_1 n_1 + m_2 n_2).$$
Since $32 \cdot 16 = 512 = 8^3$, this is $8(m_1 m_2 n_1 n_2)^{2/3} + 4(m_1 n_1 + m_2 n_2)$. $\square$

**Lemma 4 (Explicit cross-term bounds).** Let $1 \le i \le j \le k$ and $1 \le i' \le j' \le k$ with $(i, j) \ne (i', j')$, and set $T_{\{i,j\}, \{i',j'\}} := \sum_{u > 0} f_{ij}(u) f_{i'j'}(u)$. Then:
1. *(Type I: $i = j$, $i' = j'$, $i \ne i'$)*
   $$T_{\{i,i\}, \{i',i'\}} \le 8 (a_i a_{i'})^{4/3} + 9 a_i a_{i'}.$$
2. *(Type II: $i = j$, $i' < j'$)*
   $$T_{\{i,i\}, \{i',j'\}} \le 32 a_i^{4/3} (a_{i'} a_{j'})^{2/3} + 16 a_i(a_{i'} + a_{j'}) + 5 a_i \min(a_{i'}, a_{j'}).$$
3. *(Type III: $i < j$, $i' < j'$, $(i, j) \ne (i', j')$)*
   $$T_{\{i,j\}, \{i',j'\}} \le 64 (a_i a_j a_{i'} a_{j'})^{2/3} + 16 (a_i + a_j)(a_{i'} + a_{j'}) + 12 \min(a_i, a_j)\min(a_{i'}, a_{j'}).$$

*Proof.* Because $0 < r_1 < \dots < r_k$ are strictly distinct and $(i, j) \ne (i', j')$ with $i \le j$ and $i' \le j'$, the multisets $\{r_i, r_j\}$ and $\{r_{i'}, r_{j'}\}$ are distinct, so Lemma 2 applies to the transfer map $\Psi(\theta) = \arccos(c + \lambda \cos\theta)$. For $p = r_i e^{i\alpha_1} \in A_i$ and $q = r_j e^{i\alpha_2} \in A_j$, $\|p - q\|^2 = r_i^2 + r_j^2 - 2 r_i r_j \cos(\alpha_2 - \alpha_1)$.

For any $u > 0$ with $u \notin \{|r_i - r_j|, r_i + r_j\}$ (i.e., angular separation $\delta \in (0, \pi)$):
- If $i = j$, every unordered pair $\{p, q\} \subset A_i$ at distance $u$ has a unique ordering $(\alpha_1, \alpha_2) \in \Theta_i^2$ with $\operatorname{mod}_{2\pi}(\alpha_2 - \alpha_1) \in (0, \pi)$. Write $f_{ii}^+(u) = f_{ii}(u)$ for this count.
- If $i < j$, every pair $(p, q) \in A_i \times A_j$ at distance $u$ satisfies either $\operatorname{mod}_{2\pi}(\alpha_2 - \alpha_1) \in (0, \pi)$ (count $f_{ij}^+(u)$) or $\operatorname{mod}_{2\pi}(\alpha_1 - \alpha_2) \in (0, \pi)$ (count $f_{ij}^-(u)$), mutually exclusively, so $f_{ij}(u) = f_{ij}^+(u) + f_{ij}^-(u)$.

Notice also the exact boundary multiplicities:
- At $u = 2 r_i$ ($\theta = \pi$, antipodal pairs in $A_i$), $f_{ii}(2 r_i) \le a_i / 2$.
- At $u = r_{j'} - r_{i'}$ ($\phi = 0$, same-ray pairs) and $u = r_{j'} + r_{i'}$ ($\phi = \pi$, opposite-ray pairs) for $i' < j'$, each point in $A_{i'}$ has at most $1$ mate in $A_{j'}$ and vice versa, so $f_{i'j'}(r_{j'} \pm r_{i'}) \le \min(a_{i'}, a_{j'})$.

We now sum over boundary distances, the at most one inflection distance $u_*$ from Lemma 2(3), and the remaining open subintervals of $I_{\mathrm{dom}}$ (note that if any boundary or inflection distances coincide, summing their upper bounds only overcounts a sum of nonnegative terms):

1. *(Type I)* Boundary distances $u \in \{2 r_i, 2 r_{i'}\}$ contribute at most $\frac{1}{2} a_i \cdot a_{i'} + a_i \cdot \frac{1}{2} a_{i'} = a_i a_{i'}$ (using Lemma 1(a)). By Lemma 2(3), there is **no** inflection point, leaving a single open interval $I_{\mathrm{dom}}$ and a single orientation $(+, +)$. The Sub-lemma gives $8(a_i^2 a_{i'}^2)^{2/3} + 4(a_i a_{i'} + a_i a_{i'}) = 8(a_i a_{i'})^{4/3} + 8 a_i a_{i'}$. Adding the boundary bound yields $8(a_i a_{i'})^{4/3} + 9 a_i a_{i'}$.

2. *(Type II)* Boundary distances $u \in \{2 r_i, r_{j'} - r_{i'}, r_{j'} + r_{i'}\}$ contribute at most $\frac{1}{2} a_i \cdot 2\min(a_{i'}, a_{j'}) + a_i \min(a_{i'}, a_{j'}) + a_i \min(a_{i'}, a_{j'}) = 3 a_i \min(a_{i'}, a_{j'})$. The at most one inflection distance $u_*$ contributes at most $f_{ii}(u_*) f_{i'j'}(u_*) \le 2 a_i \min(a_{i'}, a_{j'})$. On the remaining at most $2$ open subintervals $I_1, I_2 \subset I_{\mathrm{dom}}$, there are $2$ orientations: $(+, +)$ with $(U_1, U_2, V_1, V_2) = (\Theta_i, \Theta_i, \Theta_{i'}, \Theta_{j'})$ and $(+, -)$ with $(\Theta_i, \Theta_i, \Theta_{j'}, \Theta_{i'})$. Applying the Sub-lemma to each of the at most $4$ subproblems yields
   $$4 \cdot 8 (a_i^2 a_{i'} a_{j'})^{2/3} + 4 \cdot 4(a_i a_{i'} + a_i a_{j'}) = 32 a_i^{4/3} (a_{i'} a_{j'})^{2/3} + 16 a_i(a_{i'} + a_{j'}).$$
   Adding $5 a_i \min(a_{i'}, a_{j'})$ gives (2).

3. *(Type III)* Boundary distances $u \in \{r_j \pm r_i, r_{j'} \pm r_{i'}\}$ (at most $4$ distances) each have one factor bounded by $\min$ and the other by $2\min$, contributing at most $4 \cdot 2 \min(a_i, a_j)\min(a_{i'}, a_{j'}) = 8 \min(a_i, a_j)\min(a_{i'}, a_{j'})$. The at most one inflection distance $u_*$ contributes at most $4 \min(a_i, a_j)\min(a_{i'}, a_{j'})$. On each of the at most $2$ open subintervals, there are $4$ orientations $(\pm, \pm)$ corresponding to $(U_1, U_2) \in \{(\Theta_i, \Theta_j), (\Theta_j, \Theta_i)\}$ and $(V_1, V_2) \in \{(\Theta_{i'}, \Theta_{j'}), (\Theta_{j'}, \Theta_{i'})\}$. Summing $4(m_1 n_1 + m_2 n_2)$ over the $4$ orientations gives $8(a_i + a_j)(a_{i'} + a_{j'})$, and summing over the at most $2$ subintervals gives $64(a_i a_j a_{i'} a_{j'})^{2/3} + 16(a_i + a_j)(a_{i'} + a_{j'})$. Adding $12 \min(a_i, a_j)\min(a_{i'}, a_{j'})$ gives (3). $\square$

*Proof of Theorem 1.* Expanding $E(P) = \sum_{u > 0} \bigl(\sum_{1 \le i \le j \le k} f_{ij}(u)\bigr)^2$ yields
$$E(P) = \sum_{i=1}^k E(A_i) + \sum_{1 \le i < j \le k} E(A_i, A_j) + 2 \sum_{\substack{1 \le i \le j \le k,\; 1 \le i' \le j' \le k \\ (i, j) <_{\mathrm{lex}} (i', j')}} T_{\{i,j\}, \{i',j'\}}.$$
Applying Lemma 1 to the diagonal terms and Lemma 4 to every cross term immediately gives $E(P) \le Q(a_1, \dots, a_k) + R(a_1, \dots, a_k)$.

To obtain the simplified global form for $k \ge 2$, partition the set of ordered $4$-tuples $(p, q, r, t) \in \{1, \dots, k\}^4$ with $\{p, q\} \ne \{r, t\}$ into three pairwise disjoint subsets:
- $W_{\mathrm{I}} := \{(p, p, r, r) : p \ne r\}$ (each unordered pair $\{i, i'\}$ with $i < i'$ accounts for $2$ tuples in $W_{\mathrm{I}}$, while our Type I coefficient in $R$ is $16 \le 16 \cdot 2$);
- $W_{\mathrm{II}} := \{(p, q, r, t) : (p = q \text{ and } r \ne t) \text{ or } (p \ne q \text{ and } r = t)\}$ (each pair $(i; i' < j')$ accounts for $4$ distinct tuples $(i, i, i', j'), (i, i, j', i'), (i', j', i, i), (j', i', i, i)$ even if $i \in \{i', j'\}$, matching our Type II coefficient $64 = 16 \cdot 4$);
- $W_{\mathrm{III}} := \{(p, q, r, t) : p \ne q,\; r \ne t,\; \{p, q\} \ne \{r, t\}\}$ (each unordered pair of distinct edges $\{i, j\} \ne \{i', j'\}$ accounts for $8$ distinct tuples, matching our Type III coefficient $128 = 16 \cdot 8$).

Because none of $W_{\mathrm{I}}, W_{\mathrm{II}}, W_{\mathrm{III}}$ contains $(i_1, i_1, i_1, i_1)$ where $a_{i_1} = a_{(1)}$, the sum of all fractional-power terms in $R(a_1, \dots, a_k)$ is at most
$$16 \sum_{(p, q, r, t) \ne (i_1, i_1, i_1, i_1)} (a_p a_q a_r a_t)^{2/3} = 16 \left(\sum_{i=1}^k a_i^{2/3}\right)^4 - 16 a_{(1)}^{8/3}.$$
By Hölder's inequality, $\sum_{i=1}^k a_i^{2/3} \le k^{1/3} (\sum_{i=1}^k a_i)^{2/3} = k^{1/3} n^{2/3}$, so $16(\sum a_i^{2/3})^4 \le 16 k^{4/3} n^{8/3}$.

For the quadratic terms in $R(a_1, \dots, a_k)$, using $\min(x, y) \le \frac{1}{2}(x + y)$ gives:
- Type I sum: $18 \sum_{i < i'} a_i a_{i'} \le 9 n^2$;
- Type II sum: $\le 37 \sum_{i=1}^k a_i \sum_{i' < j'} (a_{i'} + a_{j'}) = 37 (k - 1) n^2$;
- Type III sum: $\le 38 \sum_{\{i,j\} < \{i',j'\}} (a_i + a_j)(a_{i'} + a_{j'}) \le 19 \bigl(\sum_{i < j} (a_i + a_j)\bigr)^2 = 19 (k - 1)^2 n^2$.
Since $k \ge 2$ implies $1 \le k - 1 \le (k - 1)^2$, the sum of these quadratic terms is at most $(19(k-1)^2 + 37(k-1) + 9) n^2 \le 65 (k - 1)^2 n^2$. $\square$

---

### 3.5. Proof of Theorem 2

*(1) Exact cubic envelope.* Relabel so $a_1 \ge a_2 \ge \dots \ge a_k \ge 0$ with $\sum_{i=1}^k a_i = n$, $a_1 = \alpha n$, and $s = n - a_1 = \sum_{j=2}^k a_j$.

First, observe the exact algebraic identity
$$n \sum_{i=1}^k a_i^2 = \sum_{i=1}^k a_i^3 + \sum_{1 \le i < j \le k} (a_i^2 a_j + a_i a_j^2) = Q_0(a_1, \dots, a_k) + \frac{1}{2} \sum_{i=1}^k a_i^3 + \sum_{1 \le i < j \le k} a_i a_j (a_i - a_j),$$
so
$$Q_0(a_1, \dots, a_k) = \sum_{i=1}^k a_i^2\left(n - \frac{1}{2} a_i\right) - \sum_{1 \le i < j \le k} a_i a_j (a_i - a_j).$$
- **Case $\alpha \le 1/2$.** Every $a_i \in [0, \alpha n] \subseteq [0, n/2]$, and the function $h(x) := x(n - \frac{1}{2} x)$ has $h'(x) = n - x > 0$ on $[0, n/2]$, hence is strictly increasing on $[0, n/2]$. Thus $a_i(n - \frac{1}{2} a_i) \le \alpha n(n - \frac{1}{2} \alpha n) = \alpha(1 - \frac{\alpha}{2}) n^2$ for every $i$, and every term $a_i a_j(a_i - a_j) \ge 0$. Therefore
  $$Q_0(a_1, \dots, a_k) \le \sum_{i=1}^k a_i \cdot \alpha\left(1 - \frac{\alpha}{2}\right) n^2 = \alpha\left(1 - \frac{\alpha}{2}\right) n^3 \le \frac{3}{8} n^3,$$
  with equality in the first inequality if and only if every positive $a_i$ satisfies $a_i = \alpha n$ (and hence $a_i a_j(a_i - a_j) = 0$), and equality in $\frac{3}{8} n^3$ if and only if $\alpha = 1/2$, i.e., $a_1 = a_2 = n/2$ and $a_3 = \dots = a_k = 0$.
- **Case $\alpha \ge 1/2$ ($s \le n/2$).** First note that for any non-increasing nonnegative tuple $(b_1, \dots, b_r)$ with sum $S$, expanding $\frac{1}{2} S^3$ gives
  $$\frac{1}{2} S^3 - Q_0(b_1, \dots, b_r) = \sum_{1 \le i < j \le r} \frac{1}{2} b_i b_j (3 b_i - b_j) + 3 \sum_{1 \le i < j < \ell \le r} b_i b_j b_\ell \ge 0.$$
  Applying this to $(a_2, \dots, a_k)$ (whose sum is $s$) gives $Q_0(a_2, \dots, a_k) \le \frac{1}{2} s^3$. Combined with $\sum_{j=2}^k a_j^2 \le s^2$, we obtain
  $$Q_0(a_1, \dots, a_k) = \frac{1}{2} a_1^3 + 2 a_1 \sum_{j=2}^k a_j^2 + Q_0(a_2, \dots, a_k) \le \frac{1}{2}(n - s)^3 + 2(n - s) s^2 + \frac{1}{2} s^3.$$
  Subtracting from $\frac{1}{2} n^3$ yields
  $$\frac{1}{2} n^3 - Q_0(a_1, \dots, a_k) \ge \frac{1}{2} n^3 - \frac{1}{2}(n - s)^3 - 2(n - s) s^2 - \frac{1}{2} s^3 = \frac{1}{2} s (n - s)(3n - 4s).$$
  Since $s \le n/2$ implies $n - s \ge n/2$ and $3n - 4s \ge n$, this is at least $\frac{1}{2} s \cdot \frac{n}{2} \cdot n = \frac{1}{4} s n^2$.

*(2) Asymptotic sharpness.*
- For $k \ge 2$ aligned concentric regular $m$-gons $A_i = \{r_i e^{2\pi i j / m} : 0 \le j < m\}$ ($n = km$), each $A_i$ has $E(A_i) = E(R_m) \ge \frac{1}{2} m^3 - \frac{3}{4} m^2$, and for every $1 \le i < j \le k$, rotation invariance by $2\pi/m$ implies that every angle difference $\pm 2\pi \ell / m$ ($1 \le \ell < m/2$) occurs $2m$ times between $A_i$ and $A_j$, yielding $E(A_i, A_j) \ge 2 m^3 - 2 m^2$. Dropping nonnegative cross terms gives
  $$E(P) \ge \sum_{i=1}^k E(A_i) + \sum_{1 \le i < j \le k} E(A_i, A_j) \ge k \left(\frac{1}{2} m^3 - \frac{3}{4} m^2\right) + \binom{k}{2}(2 m^3 - 2 m^2) = \frac{2k - 1}{2 k^2} n^3 - O_k(n^2).$$
  For $k = 2$, rotating $A_2$ by $\pi/m$ preserves $E(A_1, A_2) \ge 2 m^3 - 2 m^2$ and places $P$ in strictly convex position whenever $\cos(\pi/m) < r_1/r_2 < 1$ (proved in Theorem 3(1)).
- For $k = 2$ and $b = qa$ ($n = (q+1)a$, $\gamma := a/n = 1/(q+1)$), taking aligned regular polygons $A_1 = \{r_1 e^{2\pi i j / a} : 0 \le j < a\} \subset C(O, r_1)$ and $A_2 = \{r_2 e^{2\pi i j / (qa)} : 0 \le j < qa\} \subset C(O, r_2)$ and setting $A_i' := r_i^{-1} A_i \subset S^1$ gives $A_1' \subset A_2'$ on $S^1$. Since $A_2'$ is invariant under all $b$ rotations in $R_b$, for every $w \in R_b$ we have $|A_2' \cap w A_1'| = a$. Pairing $w$ with $\bar{w}$ for $w \ne \pm 1$ yields $E(A_1, A_2) \ge 2 a^2 b - 2 a^2$, hence $E(P) \ge E(R_a) + E(R_b) + E(A_1, A_2) = Q_0(a, b) - O(n^2)$.

*(3) Strict Erdős–Fishburn bound.*
**Case $k = 2$.** Let $1 \le a \le b$ with $a + b = n$, $\gamma := a/n \in (0, 1/2]$, and $\beta := b/n = 1 - \gamma \in [1/2, 1)$. Using $E(R_n) \ge \frac{1}{2} n^3 - \frac{3}{4} n^2$ and $a^2 + b^2 = n^2 - 2ab$, the main-term deficit is
$$E(R_n) - Q(a, b) \ge \frac{1}{2} a b (3n - 4a) + \frac{1}{2}(a^2 + b^2) - \frac{3}{4} n^2 = \frac{1}{2} a \beta (4\beta - 1) n^2 - \frac{1}{4} n^2 - ab.$$
By Theorem 1 (for $k = 2$, only Type I and two Type II cross terms appear),
$$R(a, b) = 16 a^{4/3} b^{4/3} + 18 ab + 64 a^2 b^{2/3} + 42 a^2 + 32 ab + 64 a^{2/3} b^2 + 32 b^2 + 42 ab.$$
Grouping terms and adding $\frac{1}{4} n^2 + ab$:
- Fractional-power terms: since $a \le b$, we have $a^{4/3} b^{4/3} \le a^{2/3} b^2$ and $a^2 b^{2/3} \le a^{2/3} b^2$, so
  $$16 a^{4/3} b^{4/3} + 64 a^2 b^{2/3} + 64 a^{2/3} b^2 \le 144 a^{2/3} b^2 = 144 a^{2/3} \beta^2 n^2.$$
- Quadratic terms: since $a \le b$ and $n = a + b \le 2b$, we have $\frac{1}{4} n^2 \le b^2$, so
  $$32 b^2 + 42 a^2 + 93 ab + \frac{1}{4} n^2 \le (32 + 42 + 93 + 1) b^2 = 168 \beta^2 n^2.$$
Now let $D(\gamma) := \frac{1}{2} \beta (4\beta - 1)$. Since $\beta \ge 1/2$, we have $4\beta - 1 \ge 2\beta$, whence $\beta^2 \le \frac{1}{2} \beta (4\beta - 1) = D(\gamma)$! Therefore
$$\frac{E(R_n) - E(P)}{n^2} \ge D(\gamma) \bigl(a - 144 a^{2/3} - 168\bigr).$$
Whenever $a \ge 145^3 = 3{,}048{,}625$, we have $a^{1/3} \ge 145$, so $a - 144 a^{2/3} = a^{2/3}(a^{1/3} - 144) \ge 145^2 = 21{,}025 > 168$, and since $D(\gamma) \ge 1/4 > 0$, we conclude $E(P) < E(R_n)$.

**Case general $k \ge 2$.** Set $A := a_{(1)}^{2/3}$ and $\sigma := \sum_{j=2}^k a_{(j)}^{2/3}$. By Hölder's inequality, $\sigma \le (k - 1)^{1/3} s^{2/3}$. Combine Theorem 1's global bound with $E(R_n) \ge \frac{1}{2} n^3 - \frac{3}{4} n^2$ (absorbing $\frac{3}{4} n^2$ into $65(k-1)^2 n^2 + \frac{3}{4} n^2 \le 66(k-1)^2 n^2$ for $k \ge 2$):
- *Subcase $s \le n/2$.* Then $s \le a_{(1)}$, so $s^{2/3} \le A$ and $\sigma \le (k - 1)^{1/3} A$. Expanding $(A + \sigma)^4 - A^4 = \sigma(4 A^3 + 6 A^2 \sigma + 4 A \sigma^2 + \sigma^3)$ and using $1 \le (k-1)^{1/3}$ gives
  $$16\bigl((A + \sigma)^4 - A^4\bigr) \le 16 \sigma A^3 \bigl(4 + 6(k-1)^{1/3} + 4(k-1)^{2/3} + (k-1)\bigr) \le 240 (k - 1)^{4/3} s^{2/3} n^2,$$
  since $A^3 = a_{(1)}^2 \le n^2$. By part (1), $\frac{1}{2} n^3 - Q_0 \ge \frac{1}{4} s n^2$, so
  $$\frac{E(R_n) - E(P)}{n^2} \ge \frac{1}{4} s - 240 (k - 1)^{4/3} s^{2/3} - 66 (k - 1)^2.$$
  For $s \ge 961^3 (k - 1)^4$, we have $s^{1/3} \ge 961 (k - 1)^{4/3}$, so
  $$\frac{1}{4} s - 240(k-1)^{4/3} s^{2/3} = \frac{1}{4} s^{2/3}\bigl(s^{1/3} - 960(k-1)^{4/3}\bigr) \ge \frac{961^2}{4} (k - 1)^4 > 66 (k - 1)^2,$$
  giving $E(P) < E(R_n)$.
- *Subcase $s > n/2$.* Then $a_{(1)} < n/2$, so by part (1), $\frac{1}{2} n^3 - Q_0 \ge \frac{1}{8} n^3$, and Theorem 1 gives
  $$\frac{E(R_n) - E(P)}{n^2} \ge \frac{1}{8} n - 16 k^{4/3} n^{2/3} - 66 (k - 1)^2.$$
  For $k \ge 2$, $k \le 2(k - 1)$, so $128 k^{4/3} \le 128 \cdot 2^{4/3} (k - 1)^{4/3} < 323 (k - 1)^{4/3} < 960 (k - 1)^{4/3}$. Since $n > s \ge 961^3 (k - 1)^4$, we have $n^{1/3} > 961 (k - 1)^{4/3}$, whence
  $$\frac{1}{8} n - 16 k^{4/3} n^{2/3} = \frac{1}{8} n^{2/3}\bigl(n^{1/3} - 128 k^{4/3}\bigr) > \frac{961^2}{8} (k - 1)^{8/3} \ge \frac{961^2}{8} (k - 1)^2 > 66 (k - 1)^2,$$
  again giving $E(P) < E(R_n)$. $\square$

---

### 3.6. Proof of Theorem 3

Let $k \ge 2$ and $0 < r < 1$. Write the vertices of $P_{k, r}$ in strictly increasing angular order $v_0, v_1, \dots, v_{2k-1}$ where $v_{2j} = (\cos\frac{2\pi j}{k}, \sin\frac{2\pi j}{k})$ and $v_{2j+1} = (r\cos\frac{(2j+1)\pi}{k}, r\sin\frac{(2j+1)\pi}{k})$.

*(1) Convexity criterion.* By $C_k$ rotational symmetry, every consecutive triple $(v_\ell, v_{\ell+1}, v_{\ell+2})$ (indices mod $2k$) has signed determinant $\det(v_{\ell+1} - v_\ell, v_{\ell+2} - v_{\ell+1}) = \det(v_\ell, v_{\ell+1}) + \det(v_{\ell+1}, v_{\ell+2}) + \det(v_{\ell+2}, v_\ell)$ equal to one of two values:
- For $\ell$ even: $r\sin\frac{\pi}{k} + r\sin\frac{\pi}{k} - \sin\frac{2\pi}{k} = 2\sin\frac{\pi}{k}(r - \cos\frac{\pi}{k})$.
- For $\ell$ odd: $r\sin\frac{\pi}{k} + r\sin\frac{\pi}{k} - r^2 \sin\frac{2\pi}{k} = 2r\sin\frac{\pi}{k}(1 - r\cos\frac{\pi}{k}) > 0$ (since $0 < r < 1$).

Because the rays from $O$ to $v_0, \dots, v_{2k-1}$ wind once around $O$ in strictly increasing order, $P_{k, r}$ is strictly convex if and only if all $2k$ consecutive turning determinants are strictly positive, which for $0 < r < 1$ holds if and only if $r > \cos(\pi/k)$.

*(2) Exact two-value energy law for $k \ge 3$.* Set $\alpha := \frac{\pi}{k}$, $m := \lfloor k/2 \rfloor$, and $m' := \lceil k/2 \rceil$. The squared distances in $P_{k, r}$ belong to three lists:
- Outer chords: $a_j := 4\sin^2(j\alpha) = 2 - 2\cos(2j\alpha)$ for $1 \le j \le m$, each of multiplicity $k$ (except $a_m = 4$ has multiplicity $k/2$ when $k$ is even).
- Inner chords: $b_j(r) := r^2 a_j$ for $1 \le j \le m$, with the same multiplicities.
- Cross chords: $c_j(r) := 1 + r^2 - 2r\cos((2j+1)\alpha)$ for $0 \le j \le m' - 1$, each of multiplicity $2k$ (except $c_m(r) = (1 + r)^2$ has multiplicity $k$ when $k$ is odd).

If no two entries from different lists coincide, summing the squared multiplicities directly gives
$$E_{\mathrm{base}}(k) = \begin{cases} 2 \cdot m \cdot k^2 + m \cdot (2k)^2 + k^2 = 3 k^3 - 2 k^2, & k = 2m + 1 \text{ odd}, \\[6pt] 2\bigl((m-1) k^2 + (k/2)^2\bigr) + m \cdot (2k)^2 = 3 k^3 - \dfrac{3}{2} k^2, & k = 2m \text{ even}. \end{cases}$$

We now prove four strict ordering inequalities valid for every $r \in (\cos\alpha, 1)$ and $k \ge 3$:

- **(i) $b_j(r) < a_j$ for all $1 \le j \le m$.** Immediate from $0 < r < 1$ and $a_j > 0$.

- **(ii) $a_j < c_j(r)$ for all $1 \le j \le m - 1$.** Since $j \ge 1$, $(2j+1)\alpha \ge 3\alpha > \alpha$, so $\cos((2j+1)\alpha) < \cos\alpha < r$, whence $c_j'(r) = 2(r - \cos((2j+1)\alpha)) > 0$ on $[\cos\alpha, 1]$. At $r = \cos\alpha$, using $2\cos\alpha\cos((2j+1)\alpha) = \cos(2j\alpha) + \cos((2j+2)\alpha)$ and $\cos(2j\alpha) - \cos((2j+2)\alpha) = 2\sin((2j+1)\alpha)\sin\alpha$, we obtain
  $$c_j(\cos\alpha) - a_j = \cos^2\alpha - 1 + \cos(2j\alpha) - \cos((2j+2)\alpha) = \sin\alpha\Bigl(2\sin((2j+1)\alpha) - \sin\alpha\Bigr).$$
  For $1 \le j \le m - 1$, we have $\alpha < (2j+1)\alpha \le \pi - \alpha$, so $\sin((2j+1)\alpha) \ge \sin\alpha > 0$, whence $c_j(\cos\alpha) - a_j \ge \sin^2\alpha > 0$. Monotonicity gives $c_j(r) > a_j$ for all $r \in (\cos\alpha, 1)$.

- **(iii) $c_j(r) < b_{j+1}(r)$ for all $0 \le j \le \lfloor(k-3)/2\rfloor$ (i.e., $0 \le j \le m - 1$ for odd $k$, and $0 \le j \le m - 2$ for even $k$).** Consider the quadratic
  $$f_j(r) := b_{j+1}(r) - c_j(r) = \bigl(4\sin^2((j+1)\alpha) - 1\bigr) r^2 + 2\cos((2j+1)\alpha)\, r - 1.$$
  At $r = 1$, $f_j(1) = a_{j+1} - c_j(1) = 2\bigl(\cos((2j+1)\alpha) - \cos((2j+2)\alpha)\bigr) > 0$ since $0 < (2j+1)\alpha < (2j+2)\alpha < \pi$.
  At $r = \cos\alpha$, writing $\beta := (2j+1)\alpha$ (so $(2j+2)\alpha = \beta + \alpha$), we have
  $$f_j(\cos\alpha) = 2\cos^2\alpha\bigl(1 - \cos(\beta+\alpha)\bigr) - \bigl(1 + \cos^2\alpha - \cos(\beta-\alpha) - \cos(\beta+\alpha)\bigr)$$
  $$= -\sin^2\alpha + \cos(\beta-\alpha) - \cos(\beta+\alpha)\cos(2\alpha).$$
  Substituting $\cos(\beta-\alpha) = \cos((\beta+\alpha) - 2\alpha) = \cos(\beta+\alpha)\cos(2\alpha) + \sin(\beta+\alpha)\sin(2\alpha)$ cancels the cosine product identically, leaving
  $$f_j(\cos\alpha) = \sin\alpha\Bigl(2\cos\alpha\sin((2j+2)\alpha) - \sin\alpha\Bigr).$$
  - If $k = 3$ (so $j = 0$, $\alpha = \pi/3$), $f_0(r) = 2 r^2 + r - 1 = (2r - 1)(r + 1) > 0$ directly for all $r > 1/2 = \cos(\pi/3)$.
  - If $k \ge 4$, then $\cos\alpha \ge \cos(\pi/4) = \frac{\sqrt{2}}{2} > \frac{1}{2}$. For $j = 0$, $2\cos\alpha\sin(2\alpha) - \sin\alpha = \sin\alpha(4\cos^2\alpha - 1) > 0$. For $1 \le j \le \lfloor(k-3)/2\rfloor$, we have $\alpha < (2j+2)\alpha \le \pi - \alpha$, so $\sin((2j+2)\alpha) \ge \sin\alpha$, giving $2\cos\alpha\sin((2j+2)\alpha) - \sin\alpha \ge \sin\alpha(2\cos\alpha - 1) > 0$. Thus $f_j(\cos\alpha) > 0$ for all $k \ge 4$.
  Finally, $f_j(r) = A r^2 + B r - 1$ satisfies $f_j(0) = -1 < 0$. If $A \le 0$, then $f_j$ is concave on $[\cos\alpha, 1]$ and positive at both endpoints, hence positive on all of $(\cos\alpha, 1)$. If $A > 0$, then $f_j$ has a unique positive root $r_+$, and $f_j(\cos\alpha) > 0$ with $\cos\alpha > 0$ forces $r_+ < \cos\alpha$, so $f_j(r) > 0$ for all $r \ge \cos\alpha$.

- **(iv) Top of the spectrum.**
  - *Odd $k = 2m + 1 \ge 3$:* We have $b_m(r) = 4 r^2 \cos^2(\frac{\pi}{2k}) < 4 r^2 < (1 + r)^2 = c_m(r)$ (since $0 < r < 1$). Together with (i)–(iii), for every $r \in (\cos\alpha, 1)$,
    $$c_0(r) < b_1(r) < a_1 < c_1(r) < \dots < c_{m-1}(r) < b_m(r) < \bigl\{a_m,\; c_m(r)\bigr\}.$$
    Hence the *only* possible coincidence among all squared distances is $a_m = c_m(r)$, i.e., $4\cos^2(\frac{\pi}{2k}) = (1 + r)^2$, whose unique positive solution is $r_*(k) = 2\cos(\frac{\pi}{2k}) - 1$. Writing $t := \cos(\frac{\pi}{2k}) \in (0, 1)$, we have $\cos(\frac{\pi}{k}) = 2t^2 - 1 < 2t - 1 < 1$, so $r_*(k) \in (\cos\alpha, 1)$. At $r = r_*(k)$, $a_m$ and $c_m(r)$ (each of multiplicity $k$) merge into multiplicity $2k$, adding $(2k)^2 - k^2 - k^2 = 2 k^2$ to $E_{\mathrm{base}}(k) = 3k^3 - 2k^2$ to give $3k^3$. For $k = 3$, $3(3^3) = 81 = E(R_6)$; for $k \ge 5$, $E(R_{2k}) - 3k^3 = k^2(k - 3) > 0$.
  - *Even $k = 2m \ge 4$:* We have $a_{m-1} = 4\sin^2(\frac{(m-1)\pi}{2m}) = 4\cos^2\alpha < 4 r^2 = b_m(r)$ (since $r > \cos\alpha$), and $c_{m-1}(r) = 1 + r^2 + 2r\cos\alpha < 1 + 1 + 2 = 4 = a_m$ (since $r < 1$). Together with (i)–(iii), for every $r \in (\cos\alpha, 1)$,
    $$c_0(r) < b_1(r) < a_1 < c_1(r) < \dots < b_{m-1}(r) < a_{m-1} < \bigl\{c_{m-1}(r),\; b_m(r)\bigr\} < a_m.$$
    Hence the *only* possible coincidence is $b_m(r) = c_{m-1}(r)$, i.e., $g(r) := 3r^2 - 2(\cos\alpha) r - 1 = 0$. Since $g(0) = -1 < 0$, $g(\cos\alpha) = -\sin^2\alpha < 0$, and $g(1) = 2(1 - \cos\alpha) > 0$, $g$ has a unique root $r_*(k) = (\cos\alpha + \sqrt{\cos^2\alpha + 3})/3$ in $(\cos\alpha, 1)$. At $r = r_*(k)$, $c_{m-1}(r)$ (multiplicity $2k$) and $b_m(r)$ (multiplicity $k/2$) merge into multiplicity $5k/2$, adding $2(2k)(k/2) = 2k^2$ to $E_{\mathrm{base}}(k) = 3k^3 - \frac{3}{2} k^2$ to give $3k^3 + \frac{1}{2} k^2$. For every even $k \ge 4$, $E(R_{2k}) - (3k^3 + \frac{1}{2} k^2) = k^2(k - \frac{7}{2}) > 0$.

For $k = 2$, $P_{2, 1/\sqrt{3}}$ has vertices $(\pm 1, 0)$ and $(0, \pm 1/\sqrt{3})$, forming a strictly convex $60^\circ$ rhombus with $5$ pairs at distance $2/\sqrt{3}$ and $1$ pair at distance $2$, giving $E = 5^2 + 1^2 = 26 > 20 = E(R_4)$.

*(3) Obstructions.*
- *Center ($r_1 = 0$):* For $m \ge 1$, $R_{6m} \subset C(O, 1)$ has $E(R_{6m}) = 9 m^2(12m - 3) = 108 m^3 - 27 m^2$. Because $6 \mid 6m$, the $60^\circ$ chord has length $1$ and occurs $6m$ times in $R_{6m}$. Adjoining $O$ adds $6m$ pairs of distance $1$, increasing $f(1)$ from $6m$ to $12m$ and increasing $E$ by $(12m)^2 - (6m)^2 = 108 m^2$. Thus $E(R_{6m} \cup \{O\}) = 108 m^3 + 81 m^2$, whereas $E(R_{6m+1}) = \frac{1}{2}(6m+1)^2(6m) = 108 m^3 + 36 m^2 + 3m$, giving a positive excess of $45 m^2 - 3m > 0$ for every $m \ge 1$.
- *Non-convex $k = 2$ ($n = 12$):* In $P_{6, \sqrt{3}}$ (scaled so $r_1 = 1, r_2 = \sqrt{3}$), the $66$ pairs have squared distances $1$ (multiplicity $6 + 12 = 18$), $3$ ($6 + 6 = 12$), $4$ ($3 + 12 = 15$), $7$ ($12$), $9$ ($6$), and $12$ ($3$), giving $E = 18^2 + 12^2 + 15^2 + 12^2 + 6^2 + 3^2 = 882 > 756 = E(R_{12})$. $\square$

---

## 4. Computational Verification and Limits

**What is computational.** None of the proofs of Theorems 1–3 rely on computation; every step is proved by hand. Two independent pure-Python standard-library verification scripts (`verify_all.py` and `verify_independent.py`, executed by `run_all.sh`) independently check:
- Lemma 1, Lemma 2 (numerical $\Psi''$ finite differences and palindromic root counts across 500 radius 4-tuples), Lemma 4, and Theorem 1 across floating-point multi-circle configurations and **exact `fractions.Fraction` stereographic rational points** (zero floating-point tolerance).
- The exact $\mathbb{Q}(\sqrt{3})$ coordinates, strict convexity (or non-convexity), and exact distance multiplicities of the $n = 4$ rhombus ($26 > 20$), the $n = 6$ non-regular strictly convex tie ($81 = 81$), the $n = 12$ non-convex obstruction ($882 > 756$), and the $n = 7, 13$ center obstructions ($189 > 147$, $1188 > 1014$).
- Direct construction of Székely's simple graph $G = (\mathcal{P}, E)$ from Lemma 3 (verifying zero parallel edges, zero adjacent-edge crossings, $\operatorname{cr}(G) \le \binom{M}{2}$, and Euler's bound).
- Exhaustive root-finding and trigonometric identity checks for Theorem 3 ($k = 3, \dots, 35$), plus explicit negative controls (vanishing radius $r_1 = 0$, identical circle-pair types breaking Claims A and B of Lemma 3, convexity boundary $r = \cos(\pi/k)$, tampered stronger bounds for $P_{k, r}$, and $a = 144^3$ failing the sufficient $k = 2$ inequality).

**Honest limits.**
- The printed cubic bound $E(P) \ll n^3$ of Erdős Problem #94 was already solved by Lefmann–Thiele (1995) and formalized in Lean (2026); the general Erdős–Fishburn conjecture (`erdos_94.variants.regular_ngon`) for arbitrary convex $n$-gons remains open.
- In Theorem 2(3), the explicit thresholds $a_0 = 145^3 = 3{,}048{,}625$ (for $k = 2$) and $s_0(k) = 961^3(k-1)^4$ (for $k \ge 2$) are not claimed to be optimal, and the regime $1 \le s < s_0(k)$ on $k \ge 2$ concentric circles (for general asymmetric sets without a large regular subset) is not resolved by our crossing-number bound alone.
- For sufficiently large $k$, the asymptotic inequality $E(P_{k,r}) < E(R_{2k})$ also follows from Yi Yu (Zenodo `24767540`, superseding `24739672`/`24767484`), because $P_{k,r}$ contains a regular $k$-gon of proportion $1/2 > 1/(2 + \sqrt{7})$; Theorem 3 gives the exact two-value formula for every $k \ge 3$ and the strict inequality for every $k \ge 4$ ($n \ge 8$).
- For general convex $n$-gons not restricted to boundedly many concentric circles, Theorem 1 does not apply directly.

---

## 5. References

- **Formal Conjectures (Google DeepMind):** `FormalConjectures/ErdosProblems/94.lean` (`Erdos94.erdos_94` and open variant `Erdos94.erdos_94.variants.regular_ngon`), opened at `https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/94.lean`.
- **Lefmann & Thiele (1995):** *Point sets with distinct distances*, Combinatorica 15 (1995), 379–408 (cited via Formal Conjectures and `plby/lean-proofs`).
- **Lean 4 formalization of Erdős #94 (`plby/lean-proofs`):** `src/latest/ErdosProblems/Erdos94.lean`, opened at `https://raw.githubusercontent.com/plby/lean-proofs/main/src/latest/ErdosProblems/Erdos94.lean`.
- **Pach & de Zeeuw (2014/2017):** *Distinct distances on algebraic curves in the plane*, Combinatorics, Probability and Computing (identifying concentric circles as an exceptional $\Theta(n^3)$ curve family).
- **Yi Yu (3 December 2026):** *Erdős–Fishburn Conjecture Holds for Large Regular Polygons With Restricted Additions*, Zenodo `10.5281/zenodo.24767540` (metadata opened via Zenodo API; concyclic result cited via review of `6ftxsh`).
- **Iban Ameztoy (28 December 2026):** MathMining submission `6ftxsh` on Erdős #94 (non-regular concyclic gap $2E(P) \le n(n-1)^2$; review read via `erdosproblemaday.com/submission/6ftxsh`).
