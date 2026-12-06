# Single-defect repair and three row types in Rota basis arrays

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Version:** 1.0.0 (December 6, 2026)

## Abstract

An array of $n$ bases of a rank-$n$ matroid has defect one if exactly one column has rank $n-1$ and all other columns are bases. We study repair by transpositions within rows while the total rank defect stays at most one. A common full flag tight on every row gives a repair in at most $\lfloor n/2 \rfloor (n-1)$ transpositions, with the factor $\lfloor n/2 \rfloor$ attained by a graphic family of width one. For two row bases with multiplicities $n-2, 2$, we prove a linear bound $\lfloor (n-2)/2 \rfloor + 7n - 8$ when at most one coordinate flat of corank two of the majority basis contains a minority element.

For three row types, asymmetric block contraction gives an exact rainbow basis decomposition in every matroid whenever the multiplicities are $(a, b, 1)$ with $a \ne b$ (Theorem 4.3). Over every field the first two types can then be placed before the singleton basis is given. More generally, for any fixed unequal positive $b, c$ and $t = b + c$, exact decomposition holds in every matroid for $(a, b, c)$ whenever $a \ge t(t-2)$ (Corollary 4.4). Finite proofs give sharp repair distances in rank three (2) and rank four with multiplicities $(2, 2)$ (3), a ten-step bound for rank-five binary matroids with two row types, and minimal graphic obstructions to non-revisiting local transfer rules.

## Repository contents

- `paper/main.tex` - LaTeX source of the manuscript (15 pages).
- `paper/main.pdf` - Compiled PDF of Version 1.0.0.
- `verification/verify_all.py` - Sequential offline driver rebuilding and validating all 27 computational and manuscript stages.
- `verification/checks/` - Standalone C++ and Python standard-library verifiers and certified data slices.

## Reproducibility

Compile the manuscript with Tectonic (or `pdflatex`):

```bash
tectonic -X compile paper/main.tex
```

Run the complete 27-stage offline verification suite (Python 3.10+ and C++17 compiler):

```bash
python3 verification/verify_all.py
```

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the single-defect repair and three-row-type Rota basis array problems, directed the proof strategy, and take full responsibility for the mathematical content of the paper. AI assistants (Codex and Antigravity) contributed substantially to proof exploration, verification scripting, and manuscript drafting.

## License

The manuscript (`paper/main.tex`, `paper/main.pdf`) is released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The accompanying verification source code (`verification/`) is released under the MIT License. See `LICENSE` for details.
