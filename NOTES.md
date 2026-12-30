# Research Notes and Prior-Art Log — Erdős Problem #94

## 1. Initial Candidate Screening (2026-12-29 / 2026-12-30)

Screened the five assigned untouched prize candidates using `ops/mm.py`, `ops/status.py`, `COUNTED.md`, `ops/rev.py`, `erdosproblemaday.com/problem/N`, and Formal Conjectures (`FormalConjectures/ErdosProblems/N.lean`):

- **#94** (£25): `open for partials | counted partials: 1 | set aside: 0`. Status: `solved` (printed cubic bound: Lefmann–Thiele 1995, Lean formalization 2026 in `plby/lean-proofs`). Open variant `erdos_94.variants.regular_ngon` (Erdős–Fishburn regular $n$-gon maximization conjecture). Only 1 counted submission: `6ftxsh` (2026-12-28, Iban Ameztoy, VERIFIED), proving for non-regular concyclic $A \subset S^1$ that $2E(A) \le n(n-1)^2$ with equality iff $n$ is even and $A$ is a rotated regular $(n+1)$-gon minus one vertex.
- **#95** ($500): `open for partials | counted partials: 1 | set aside: 0`. Status: `solved` (Guth–Katz). Only 1 counted submission: `omsb6k` (2026-12-28, Iban Ameztoy, VERIFIED), proving 1D second gap $M(n) - E(P) \in \{0, 2(n-2)\} \cup [4(n-3), \infty)$.
- **#104** ($100): `open for partials | counted partials: 2 | set aside: 2`. Four submissions in `COUNTED.md` (`21eopc`, `m3ng8y`, `7f5zrd`, `72buc3`); `7f5zrd` verified an existing Lean 4 proof of `Erdos104.erdos_104` from Open Math Agents (Dec 2026), and three others gave lower-bound point-set tables.
- **#89** ($500): `open for partials | counted partials: 4 | set aside: 1`. Heavily active with recent full-problem claim (`wqb72x`, Liam Price 2612.03581v1) and lattice-sieve partials (`bc6jt4`, `on7go6`, etc.).
- **#120** ($100): `open for partials | counted partials: 5 | set aside: 0`. Five submissions (`di002s`, `mreokx`, `wbsvsh`, `farazx`, `avwzpj`) covering routing trees, digit masks, and symmetric Cantor sets.

**Selection:** Chose **#94** as highest-ROI because only 1 submission exists (restricted to $k = 1$ circle), and the open Erdős–Fishburn conjecture (`erdos_94.variants.regular_ngon`) has a wide-open, structurally fundamental multi-circle concentric regime.

---

## 2. Prior-Art Searches Performed

### 2.1. Problem-specific searches (before formulating theorems)
1. `python3 ops/mm.py 94` -> `94 | open for partials | counted partials: 1 | set aside: 0`.
2. `python3 ops/status.py 94` -> `94 | status: solved | claim: proved | updated 2026-10-08 | claims 2: 1995_09_01_lefmann_thiele, 2026_01_15_dingding`.
3. `python3 -I ops/rev.py 6ftxsh` -> Read full review of Iban Ameztoy's submission (2026-12-28) on non-regular concyclic sets and its citation of Yi Yu's preprint (Zenodo 24767540, 2026-12-03).
4. `curl -sS https://zenodo.org/api/records/24767540` -> Read title and abstract of Yi Yu's preprint: *Erdős–Fishburn Conjecture Holds for Large Regular Polygons With Restricted Additions* — proves $E(P) \le E(R_n)$ for concyclic sets and for a regular $m$-gon plus at most $\lambda m$ points ($0 < \lambda < 1 + \sqrt{7}$, $m$ large, no center, no three collinear added points). Does not treat general $k \ge 2$ concentric circles without a large regular subset, nor the exact $D_k$-symmetric $2k$-gon classification.
5. `curl -sS https://erdosproblemaday.com/report/94` -> `Not found`.
6. `curl -sS https://erdosproblemaday.com/problem/94` -> Confirmed Formal Conjectures statement, OEIS A387858 ($E(R_n)$).
7. `curl -sS https://raw.githubusercontent.com/google-deepmind/formal-conjectures/main/FormalConjectures/ErdosProblems/94.lean` -> Read exact formal statements of `erdos_94`, `erdos_94.variants.no_three_on_a_line`, and open `erdos_94.variants.regular_ngon`.
8. `python3 ops/ghtree.py 94` -> Found:
   - `plby/lean-proofs` (`Erdos94.lean`, inspected: proves $S(P) \le \frac{3}{4} n^2(n-1)$ via Lefmann–Thiele's perpendicular bisector bound);
   - `lefttosolve2/open-math-agents` (`R1.H1`, `R1.H2`, `R1.H3.R1.H1.R1.H1`, `R2.H1`, inspected: regular $n$-gon exact energy and pure counting lemma when $f(u) \le n$ for all $u$);
   - `rjwalters/lean-genius` (`Erdos94OQ02.lean`, inspected: formalizes the asymptotic constant question);
   - Unrelated filename matches (`erdos301`, `erdos1016`).
9. `python3 -I ops/hexagrep.py '94' 'Fishburn|concyclic|regular.*gon|distance.*multiplicit'` -> 10 matches, none on #94 distance energy or concentric circles.
10. `grep -iE '(^|[^0-9])94([^0-9]|$)|fishburn|convex.*dist' ops/nistal.txt` -> 0 matches.
11. `python3 -I ops/prior.py 'Erdos Problem 94' 'convex polygon distance multiplicities'` -> DataCite returned 7 and 37 hits (unrelated papers / working notes); OpenAlex returned HTTP 429.
12. Web searches on Erdős–Fishburn, Lefmann–Thiele, isosceles triangles in convex polygons (Dumitrescu's $\frac{11n^2 - 18n}{12}$ bound), Pach–de Zeeuw (2014/2017) on distinct distances on algebraic curves (explicitly identifying concentric circles as an exceptional $\Theta(n^3)$ curve family), and OEIS A387858.

### 2.2. Exact-result prior-art searches (after theorems were proved)
13. `python3 -I ops/hexagrep.py 'concentric' 'Fishburn|distance.*energy|Erdos.*94|multiplicities'` -> 2 unrelated matches (`2612.00264`, `2611.01401`).
14. `grep -iE 'concentric|fishburn' ops/nistal.txt` -> 0 matches.
15. `sh ops/ghname.sh 'erdos 94' 'fishburn erdos' 'concentric distance' 'concyclic erdos' 'lefmann thiele' 'regular ngon distance'` -> Found `vibemathing/problem-erdosproblems-94` (template bounty repo; checked branches: only `main`, template contents only), `yspennstate/unit-distance-concentric-circles` (Borel 3-colorings of unit-distance graphs, unrelated), `Puniru01/erdos-982-note` (pinned distances for #982, unrelated), and unrelated repos on #97, #132, #135, #654, #982. Zero matches on #94 concentric-circle energy or $D_k$-symmetric $2k$-gons.
16. `sh ops/ghname.sh 'pach zeeuw' 'concentric circles' 'yi yu erdos' 'erdos fishburn' 'distance energy' 'ameztoy erdos'` -> Zero matches on our theorems (`iameztoy/erdos-notebook` covers `6ftxsh` on a single circle).
17. `gh api -X GET search/issues -f q='erdos 94 concentric'` and `gh api -X GET search/issues -f q='repo:1337isnot1337/solved-conjectures 94'` -> Zero relevant hits.
18. Web search `"concentric circles" ("distance energy" OR "f(u)^2" OR "distance multiplicities" OR "Erdos-Fishburn" OR "Erdos Problem 94" OR "quadruples")` and `"distinct distances" "concentric circles" OR "two circles" Sharir OR Sheffer OR "de Zeeuw" OR Pach OR Charalambides` -> Confirmed Pach–de Zeeuw (2014) identifies concentric circles as an exceptional case where the bipartite $O(n^{8/3})$ bound breaks down, and found no prior work proving our cross-type $O_k(n^{8/3})$ decomposition, sharp $\frac{2k-1}{2k^2} n^3$ extremal law, strict $E(P) < E(R_n)$ thresholds, or exact all-$k$ $D_k$-symmetric two-circle $2k$-gon theorem.

*(Note: `ops/ztitle.py 94` and broad `ops/dcs.py` queries timed out on the DataCite API after retrieving partial pages; narrower searches and `ops/prior.py` succeeded.)*

---

## 3. Failed / Discarded Directions and Doubts

1. **Plugging Dumitrescu's $\frac{11n^2 - 18n}{12}$ isosceles bound into Lefmann–Thiele's Cauchy–Schwarz inequality:** Gives $E(P) \le \frac{17}{24} n^3 + O(n^2)$ for general convex $n$-gons, improving $\frac{3}{4} = \frac{18}{24}$ to $\frac{17}{24}$. Discarded immediately as a two-line corollary of two known results.
2. **Non-circular conics (parabola / ellipse):** By Pach–de Zeeuw (2014/2017), $n$ points on a non-circular conic already have $E(P) = O(n^{8/3}) = o(n^3)$. Discarded because the leading asymptotic is already known.
3. **Single-circle ($k = 1$) refinements:** Already covered by Yi Yu (Zenodo 24767540) and Iban Ameztoy (`6ftxsh`).
4. **Small-$s$ gap in Theorem 2(3):** For $k = 2$ without convexity, the obstruction $P_{6, \sqrt{3}}$ ($a = b = 6$, $E = 882 > 756$) shows $a_0 \ge 7$ is necessary. Our explicit constant $a_0 = 145^3 = 3{,}048{,}625$ comes from the elementary Crossing-Number constant $32^{1/3}$ and the $2$-interval worst case; it can certainly be improved quantitatively (for instance, using tighter crossing-number constants or finer case analysis on $\Psi''$), and the regime $1 \le s < s_0(k)$ for general asymmetric concentric configurations remains open. We state this honestly in `PROOF.md`.
5. **Rigorous check on Lemma 3 (adjacent-edge crossings):** Verified carefully in both the written proof and `verify_independent.py` that because two distinct curves $\gamma \ne \gamma'$ intersect in at most $1$ point (Claim A), any two edges of $G$ sharing a vertex cannot cross in their interiors, so every crossing involves $4$ distinct vertices and survives random vertex sampling with exact probability $p^4$.
