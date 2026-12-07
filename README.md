# Single-defect repair and three row types in Rota basis arrays

Qian Peng (corresponding author, [email](mailto:qianpeng@student.unimelb.edu.au), [ORCID](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu ([ORCID](https://orcid.org/0009-0008-3096-1669)).

**Local manuscript candidate v4.1.0**, 7 December 2026, 37 pages. [Manuscript](paper/main.pdf) · [TeX source](paper/main.tex) · [Published v4.0.0](https://doi.org/10.5281/zenodo.24895349)

## Results

- **A final basis supplied last.** In dimension seven over every field, three copies of each of two given bases admit a prefix accepting every final basis of the ambient space. In characteristic two the proof distinguishes the seventh column and reads a placement identity from an exterior-power coordinate. Over the integers a normalized alternating sum equals $4(\det X)^3$. It follows that $(\det X)^9\in I_7$. The least exponent lies between 3 and 9. In rank nine an integral cofactor permanent gives $4(\det X)^4\in I_9$. The gcd of the normalized coefficients from complete alternating groups is four in both ranks (Proposition 5.3 and Theorem 5.6).
- **Rank-five sparse paving matroids.** Any two bases admit a ground-set prefix accepting every final basis of the matroid. For disjoint bases the proof excludes 35 possible Hall obstructions by a 76-node relabelling tree and treats outside points by a same-colour edge swap (Theorem 5.8 and Proposition 5.10).
- **Three row multiplicities.** Over every field there is an exact decomposition whenever two of the three positive multiplicities are at most four, and whenever $a\ge b+c$, $b\ge c$ and $c\le4$. All three bases may influence these placements. For $(a,s,s)$ with $s=5,6,7,8,9$, the respective sufficient bounds on $a$ are 12, 14, 30, 48 and 56 (Theorem 6.3 and Corollaries 6.4 and 6.6).
- **Frobenius dilation.** In any prime characteristic $p$, let $k=p^e$, $e\ge0$. Both $(ka,4k,4k)$ for $a\ge1$ and $((5+7t)k,3k,4k)$ for $t\ge0$ have exact decompositions. The singleton residue in odd characteristic has a five-group integral coefficient of $-16$ (Proposition 6.5).
- **Single-defect repair.** When all row bases share a full tight flag, at most $\lfloor n/2\rfloor(n-1)$ within-row transpositions repair a defect-one array while preserving defect at most one. The paper also gives repair conditions for two minority rows and computes finite repair distances.

The general characteristic-two ambient-prefix question remains open from rank nine onward. The integral exponent and the sufficient multiplicity bounds above need not be optimal.

## Verification

Run the [portable verifier](verify.pyz) with Python 3.10 or later, a C++17 compiler and a cached Tectonic installation.

```sh
python3 -B verify.pyz --short
```

All 17 stages passed in a serial replay with a peak process-tree RSS of 332,038,144 bytes. The suite recomputes all 33 additional integer evaluations by two exact expansions and checks their reductions modulo two. A separate inclusion-exclusion calculation checks the rank-nine cofactor permanent. It replays the rank-seven and rank-nine signed alternants, all 76 Hall-tree nodes, and the semigroup conductors. The exterior-algebra, finite-field and earlier repair checks are included. The manuscript stage rebuilds the PDF and compares its bytes. The [dominance and rank certificates](verification/placements/witnesses.json), [additional block and permanent certificates](verification/placements/additional_witnesses.json) and [replay sources](verification/placements/) are available separately.

| File | SHA-256 |
| --- | --- |
| Manuscript PDF | `87d778cd4bc89bab7ddd58cb1ae5443af3bc6899705de38ffd5467c9ef8e0914` |
| Portable verifier | `569489a9885cbb4f0ed791692163e724e981bb939599bc61ed3b61ab1e41e4ce` |
