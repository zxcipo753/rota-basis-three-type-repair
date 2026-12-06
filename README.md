# Single-defect repair and three row types in Rota basis arrays

**Version 3.0.0** (December 6, 2026)

**Authors:** Qian Peng (`qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)).

## Summary of Main Results

- **All-odd-rank universal ambient prefixes (Theorem 5.2):** For every integer $m \ge 2$, in dimension $n = 2m+1$ over any field of characteristic $\ne 2$, every pair of bases $(A, B)$ admits a placement of $A^m B^m$ accepting *every* final basis in the ambient vector space, via an integral alternating sum of prefix determinants equal to $\pm 2^m (\det X)^m$ (giving $+8(\det X)^3$ in rank $7$). Proposition 5.3 proves that every partition-and-alternate coefficient is even in characteristic $2$.
- **All-field rank-five universal prefix (Theorem 5.4):** Over *every* field (including all extensions in characteristic $2$), every pair of bases in dimension $5$ admits a universal ambient prefix for $A^2 B^2$ (a single cyclic template suffices in characteristic $2$). Over $\mathbb{Z}[X_{ij}]$, the placement ideal contains $(\det X)^4$.
- **Unconditional repeated minority bases (Theorem 6.1):** Over every field, ordinary exact decompositions exist for $(a,2,2)$ for all $a \ge 1$, and for $(a,3,3)$ for all $a \ge 2$ (plus $a = 1$ in characteristic $\ne 2$ and for binary matroids).
- **Simultaneous integral prefixes (Theorems 5.9–5.11):** Every rank-five regular basis pair (543 orbits, 55,353 bases), rank-seven graphic pair, and rank-seven cographic pair (6,029,312 tree pairs) admits a single integral placement of normal determinant $\pm 1$, simultaneously valid over every field.
- **Single-defect repair & obstructions:** Flag-guided repair in at most $\lfloor n/2\rfloor(n-1)$ swaps, sparse exceptional-pair bounds for two minority rows, finite repair distances, Fourier cyclic-window obstructions, and exact distance-1/2/3 saturated rank-5/6/7 instances.

## Repository Contents

- `paper/main.tex` — LaTeX source (28 pages).
- `paper/main.pdf` — Compiled preprint (`SHA-256: 501311e17120ed929ad2f30dfac517b105ca1734ff0dd62e73350e611ded38d8`).
- `verification/identities/` — Standalone Python and C++17 verifiers for the polynomial identities, $(a,2,2)/(a,3,3)$ coefficient certificates, saturated repair distances, rank-5 regular orbit census, and rank-7 cographic census (`python3 verification/identities/run_identities.py`).
- `verification/repairs/` & `verification/prefix/` — Standalone verifiers for the repair, block-contraction, finite-field, and graphic prefix theorems (`python3 verification/verify_all.py --short`).

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the single-defect repair and three-row-type Rota basis array problems, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.
