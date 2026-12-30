**Note on status:** The printed cubic upper bound of Erdős Problem #94 ($\sum_u f(u)^2 \ll n^3$ for convex $n$-gons) was already proved by Lefmann and Thiele (1995) and formalized in Lean 4 (`plby/lean-proofs`, 2026). This partial result addresses the open **Erdős–Fishburn maximization conjecture** (`Erdos94.erdos_94.variants.regular_ngon`) in the multi-circle concentric regime; the general convex-position conjecture remains open.

Repository: https://github.com/palmentropyc/erdos-94

### Statement
For a finite set $P \subset \mathbb{R}^2$ of $n$ points, let $f_P(u)$ count unordered pairs in $P$ at distance $u > 0$, and let $E(P) := \sum_{u > 0} f_P(u)^2$. For the regular $n$-gon $R_n$, $E(R_n) = n^2(n-1)/2$ ($n$ odd) and $n^2(2n-3)/4$ ($n$ even). The open Erdős–Fishburn conjecture asks whether $E(P) \le E(R_n)$ for all convex $n$-gons and all large $n$.

### Known
- Lefmann and Thiele (1995) proved $E(P) \le \frac{3}{4} n^2(n-1)$ under no three collinear (formalized in `plby/lean-proofs`).
- Pach and de Zeeuw (2014/2017) proved $O(n^{8/3})$ distance-quadruple bounds on bounded-degree algebraic curves except for parallel lines, orthogonal lines, and **concentric circles**—making concentric circles the unique bounded-degree curve family in convex position where $E(P) = \Theta(n^3)$.
- For $k = 1$ circle, Yi Yu (Zenodo 24767540, Dec 2026) proved $E(P) \le E(R_n)$ (and for a regular $m$-gon plus $\le \lambda m$ points, $\lambda < 1 + \sqrt{7}$, $m$ large, without center or collinear added triples). Iban Ameztoy (`6ftxsh`, Dec 2026) proved the non-regular concyclic gap $2E(P) \le n(n-1)^2$ with equality test.

### Result
All three theorems below are proved by hand in `PROOF.md`:

1. **Universal multi-circle decomposition (Theorem 1).** Let $P = \bigsqcup_{i=1}^k A_i$ ($k \ge 1$, $|A_i| = a_i$, $\sum a_i = n$) lie on $k$ concentric circles of distinct positive radii $0 < r_1 < \dots < r_k$ (no convexity or symmetry assumed). With
   $$Q(a_1,\dots,a_k) := \frac{1}{2}\sum_{i=1}^k a_i^2(a_i-1) + 2\sum_{1 \le i < j \le k} a_i a_j \min(a_i, a_j),$$
   we prove an explicit self-contained bound $E(P) \le Q(a_1,\dots,a_k) + R(a_1,\dots,a_k)$, where for every $k \ge 2$,
   $$R(a_1,\dots,a_k) \le 16\left(\sum_{i=1}^k a_i^{2/3}\right)^4 - 16 a_{(1)}^{8/3} + 65(k-1)^2 n^2 \le 16 k^{4/3} n^{8/3} + 65(k-1)^2 n^2.$$

2. **Sharp cubic extremal law and strict Erdős–Fishburn bound (Theorem 2).** Writing $a_{(1)} = \max_i a_i = \alpha n$ and $s = n - a_{(1)}$:
   - If $\alpha \le 1/2$, the homogeneous part satisfies $Q_0(a_1,\dots,a_k) \le \alpha(1 - \alpha/2) n^3 \le \frac{3}{8} n^3$. For balanced $k$-circle sets ($a_i = n/k$), $E(P) \le \frac{2k-1}{2k^2} n^3 + O_k(n^{8/3})$, asymptotically sharp for every $k \ge 1$ (attained by $k$ aligned concentric regular $(n/k)$-gons, and in strictly convex position for $k = 2$).
   - If $\alpha \ge 1/2$, $\frac{1}{2} n^3 - Q_0 \ge \frac{1}{2} s(n-s)(3n-4s) \ge \frac{1}{4} s n^2$, sharp for $k = 2$ whenever $a \mid b$.
   - **Strict Erdős–Fishburn bound without convexity or symmetry:** for $k = 2$ distinct positive radii, $\min(|A_1|,|A_2|) \ge 145^3 = 3{,}048{,}625$ implies $E(P) < E(R_n)$; for any $k \ge 2$, $s \ge 961^3(k-1)^4$ implies $E(P) < E(R_n)$.

3. **Exact all-$k$ classification of strictly convex $D_k$-symmetric $2k$-gons and obstructions (Theorem 3).** For $P_{k,r} := R_k \cup (r e^{i\pi/k} R_k)$ ($k \ge 3$, $r \in (\cos(\pi/k), 1)$, the exact strict convexity range):
   - Odd $k \ge 3$: $E(P_{k,r}) = 3k^3$ at $r_*(k) = 2\cos(\pi/(2k)) - 1$, and $3k^3 - 2k^2$ otherwise.
   - Even $k \ge 4$: $E(P_{k,r}) = 3k^3 + \frac{1}{2} k^2$ at $r_*(k) = (\cos(\pi/k) + \sqrt{\cos^2(\pi/k)+3})/3$, and $3k^3 - \frac{3}{2} k^2$ otherwise.
   - Thus $E(P_{k,r}) < E(R_{2k})$ for all $k \ge 4$ ($n \ge 8$), while $P_{3, \sqrt{3}-1}$ is a **non-regular strictly convex hexagon** tying $R_6$ ($E = 81 = E(R_6)$), and $P_{2, 1/\sqrt{3}}$ is the $60^\circ$ rhombus ($E = 26 > 20 = E(R_4)$).
   - Obstructions show necessity of hypotheses in Theorem 2(3): with $r_1 = 0$, $E(R_{6m} \cup \{O\}) - E(R_{6m+1}) = 45m^2 - 3m > 0$ ($m \ge 1$); without convexity at $k = 2$, $P_{6, \sqrt{3}}$ ($a = b = 6$) gives $E = 882 > 756 = E(R_{12})$.

### Method
For any distinct radius pairs $\{r_i, r_j\} \ne \{r_{i'}, r_{j'}\}$, the angle-transfer map $\Psi(\theta) = \arccos(c + \lambda \cos\theta)$ has $\Psi''(\theta) = \lambda P(\cos\theta)/(1 - (c+\lambda\cos\theta)^2)^{3/2}$ with palindromic $P(x) = -\lambda c x^2 + (1 - c^2 - \lambda^2) x - \lambda c$. By Vieta's formula its root product is $1$, so $\Psi''$ vanishes at most once on $(0, \pi)$ (zero times when $r_i = r_j \ne r_{i'} = r_{j'}$). On each convex/concave subinterval, Székely's crossing-number argument (proved from scratch from Euler's formula) gives explicit $O(n^{8/3})$ cross-term bounds. Theorem 3 uses an exact trigonometric interlacing proof on $(\cos(\pi/k), 1)$.

### How to check
Run `sh run_all.sh` (< 1 s, pure Python 3 stdlib, zero external packages, zero `assert` statements). It runs `verify_all.py` and an independent `verify_independent.py` (exact $\mathbb{Q}(\sqrt{3})$ and `fractions.Fraction` stereographic arithmetic plus direct construction of Székely's graph $G$), with positive and negative controls.

### What is not ours
Lefmann–Thiele's $O(n^3)$ bound, `plby/lean-proofs`, Pach–de Zeeuw's curve framework, Székely's crossing-number technique, Yi Yu's concyclic/regular-subset results (Zenodo 24767540), and Iban Ameztoy's non-regular concyclic gap (`6ftxsh`).

### Status
Complete hand proofs of Theorems 1–3, checked by two independent pure-Python scripts; no human mathematician has reviewed this work. The general Erdős–Fishburn conjecture remains open.
