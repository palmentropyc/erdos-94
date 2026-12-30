# Erdős Problem #94 — Concentric-Circle Distance Energy and $D_k$-Symmetric $2k$-Gons

Partial results on the open **Erdős–Fishburn maximization conjecture** (`Erdos94.erdos_94.variants.regular_ngon`), which asks whether the regular $n$-gon $R_n$ maximizes the distance energy $E(P) = \sum_{u>0} f_P(u)^2$ among convex $n$-gons for large $n$. (The printed cubic bound $E(P) \ll n^3$ of Erdős Problem #94 was already proved by Lefmann–Thiele 1995 and formalized in Lean 4.)

## Contents
- `PROOF.md`: Self-contained hand proofs of Theorems 1–3 (universal $O_k(n^{8/3})$ cross-term decomposition on $k$ concentric circles of distinct positive radii, sharp cubic extremal law $\frac{2k-1}{2k^2} n^3$ and explicit strict Erdős–Fishburn bounds $E(P) < E(R_n)$ without convexity or symmetry, and the exact all-$k$ two-value classification of strictly convex $D_k$-symmetric two-circle $2k$-gons including the non-regular strictly convex hexagon tie $E = 81 = E(R_6)$).
- `body.md`: Concise summary of statements, methods, credits, and limits.
- `NOTES.md`: Prior-art search log, literature checks, and development notes.
- `verify_all.py`, `verify_independent.py`, `run_all.sh`: Two independent pure Python 3 stdlib verification scripts (zero external packages, zero `assert` statements, positive and negative controls).

## Reproduction
```sh
sh run_all.sh
```
Completes in under 1 second and writes logs to `logs/`.

## Use of AI
This proof, documentation, and verification code were developed and written by Google Gemini in Antigravity at Daniel Seijo's request. Every theorem was proved by hand and independently checked with two pure-Python verification scripts (`verify_all.py` and `verify_independent.py`). No human mathematician has reviewed this work.
