# Single-defect repair and three row types in Rota basis arrays

**Preprint (v2.0.0):** Qian Peng and Peiwei Wu (December 6, 2026)

## Main Results

Let $M$ be a finite matroid of rank $n$ and $R_1, \ldots, R_n$ bases of $M$. An array of row bases has defect $D(A) = \sum_{j=1}^n (n - \operatorname{rk}_M C_j)$. An input has property $\mathrm{L1}$ if every defect-one array admits a sequence of within-row transpositions reaching a rainbow basis decomposition ($D = 0$) while staying in $D \le 1$.

1. **Common-flag and flagless single-defect repair (Theorems 2.2, 3.4, 3.6 & Proposition 8.2).**
   - Under a common full tight flag, every defect-one array admits an $\mathrm{L1}$ repair of length at most $\lfloor n/2 \rfloor W \le \lfloor n/2 \rfloor(n-1)$ (sharp at $W = 1$ for all $n \ge 6$, Proposition 2.3).
   - For general matroids with multiplicities $Y^{n-2}B^2$ ($n \ge 4$) and NO common flag assumption, let $F = \mathcal{P}(B, Y)$ be the simple graph on $Y$ where $hg \in E(F)$ iff $\operatorname{cl}(Y \setminus \{h, g\})$ contains a minority element. Every input $Y^{n-2}B^2$ has property $\mathrm{L1}$ whenever $|E(F)| \le 2$ or $n > 3\Delta(F)$, with explicit swap bound $\lfloor(n-2)/2\rfloor + 2(n-1) + q(3n-4)$ (linear when $|E(F)| \le 2$, Corollary 3.7).
   - Exact minimality of strict-opening obstructions: rank 4 (with 3 exceptional edges, 24 non-graphic failures) for binary pairs and rank 5 ($F = K_n$ double-star family for all $n \ge 5$) for graphic pairs (Proposition 8.2).

2. **Block contraction and three row types in unbounded rank (Theorems 4.2, 4.3, Corollaries 4.4, 4.5, 5.8).**
   - In arbitrary matroids, every unequal singleton triple $(a, b, 1)$ ($a \ne b$) has an exact rainbow basis decomposition; over any field, the known rows can be placed before the singleton is supplied (Theorem 4.3).
   - For arbitrary unequal $b, c$ ($t = b + c$), $(a, b, c)$ admits an exact decomposition for every $a \ge t(t-2)$ (Corollary 4.4).
   - Equal-minority unbounded-rank decompositions (Corollary 5.8): $(a, 2, 2)$ admits an exact decomposition for all $a \ge 8$ over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_4, \mathbb{F}_5$, and $(a, 3, 3)$ admits an exact decomposition for all $a \ge 24$ in binary matroids.

3. **Universal prefixes for $(2,2,1)$ and $(3,3,1)$, graphic unimodular lift, and Fourier obstruction (Section 5 & Section 6).**
   - Pure matroid-exchange theorem: in an arbitrary rank-5 matroid, $A^2 B^2$ admits a universal prefix whenever $A$ and $B$ share a point or contain a parallel pair (Theorem 5.2, plus tight-hyperplane Corollary 5.3 and non-representable Vamos checks).
   - Exhaustive projective orbit theorems (Theorem 5.5, cross-verified by independent Macdonald double-coset Burnside counts): universal ambient prefixes exist for $A^3 B^3$ in binary rank 7 ($6{,}843{,}555$ orbits / $32{,}509{,}919{,}232$ bases) and for $A^2 B^2$ in rank 5 over $\mathbb{F}_3$ ($69{,}956$ orbits), $\mathbb{F}_4$ ($2{,}768{,}643$ orbits), and $\mathbb{F}_5$ ($60{,}315{,}159$ orbits / $1{,}844{,}197{,}265{,}625$ bases), with good-reduction lifting to characteristic 0 (Corollary 5.7).
   - All-field graphic prefix (Theorem 5.6): every rank-7 graphic pair ($6{,}029{,}312$ tree pairs) admits a single integral placement of $A^3 B^3$ whose seven hyperplane normals have determinant $\pm 1$, valid over every field.
   - All-rank Fourier obstruction (Theorem 6.1): for every $n = 2m+1 \equiv 3 \pmod 4$ over a field containing a primitive $n$-th root of unity, the coordinate and Fourier bases obstruct every affine cyclic placement (via the palindromic annihilator $\Lambda$), while non-affine permutations escape in rank 7 over $\mathbb{F}_{29}$ and $\mathbb{F}_{43}$.

4. **Exact small-rank repair distances and local augmentation obstructions (Sections 7 & 8).**
   - Sharp $\mathrm{L1}$ repair distances: $\le 2$ in arbitrary rank 3 ($1{,}505{,}776$ defect-one arrays), $\le 3$ for $(2,2)$ in arbitrary rank 4 ($43{,}353{,}164$ arrays), and $\le 10$ for two-type binary rank 5 ($11{,}393{,}232$ arrays) (Theorem 7.1), plus sharp fresh-donor revisit and static-exchange-graph obstructions (Section 8).

## Repository Contents

- [`paper/main.tex`](paper/main.tex) and [`paper/main.pdf`](paper/main.pdf) - LaTeX source and compiled PDF manuscript (23 pages, v2.0.0).
- [`verification/verify_all.py`](verification/verify_all.py) - unified offline verifier covering all 44 mathematical stages (26 repair/block stages in `verification/repairs/` + 18 prefix/exchange/census stages in `verification/prefix/`) plus exact manuscript table matching and deterministic Tectonic PDF rebuild.
- [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json), and [`LICENSE`](LICENSE) - citation, archive metadata, and CC-BY-4.0 license.

## Reproduction

Compile the manuscript with Tectonic (or standard `pdflatex`):

```bash
tectonic -X compile paper/main.tex
```

Run the unified verification suite (Python 3.10+ standard library and a C++17 compiler, peak RSS < 270 MB):

```bash
# Fast mode (42 stages, ~7 min; checks GF(5) Burnside count and reference hash):
python3 -B verification/verify_all.py --short

# Full mode (all 44 stages including fresh 60,315,159-orbit GF(5) witness census, ~45 min):
python3 -B verification/verify_all.py
```

## Author Contributions and Use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the single-defect repair and three-row-type Rota basis array problems, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.
