# Single-defect repair and three row types in Rota basis arrays

Qian Peng (corresponding author, [email](mailto:qianpeng@student.unimelb.edu.au), [ORCID](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu ([ORCID](https://orcid.org/0009-0008-3096-1669)).

**Version 5.0.0**, 7 December 2026, 51 pages. [Manuscript](paper/main.pdf) | [TeX source](paper/main.tex) | [Previously published v4.0.0](https://doi.org/10.5281/zenodo.24895349)

## Results

- **Three bases in finite matroids.** In even rank, any chosen type can be supplied last with all its copies. A matroid partition construction with an exact integral flow criterion gives odd-rank prefixes, including every composite equilateral triple. For sorted multiplicities $b\le y\le z$, ordinary rainbow decomposition holds when $z\ge C(b)$, where $C(1)=4$, $C(2)=C(3)=8$ and $C(b)=2b$ for $b\ge4$. Every triple is covered at minima $b=v\lambda$ with $v\ge3$ and $\lambda\ge1000$. The proportion of multiplicity triples covered tends to one, both at each rank and cumulatively (Sections 2 and 3).
- **An arbitrary ambient last basis.** In dimension $2m+1\ge5$ over every field, $m$ copies of each of two known frames can be fixed before the last basis is supplied. A sorted-column identity gives $(\det X)^m$ in the integral placement ideal for even $m$. For odd $m\ge3$ it gives $2(\det X)^m$, and a binary Specht-module identity lifts the bound to $(\det X)^{2m}$. In rank seven the exponent six is exact for the two specified generators. The full integral ideal could have a smaller exponent. In rank three an invertible Fourier frame over $\mathbb F_4$ kills every placement (Sections 4, 5 and 9).
- **Several different last bases.** For $m=rc$, $r\ge2$, in rank $(2r+1)c$, a grouped bracket has scalar $\pm\binom{2c}{c}^r$. It gives a prefix for $c$ independently supplied bases when the scalar survives and the projected rank-$c$ inputs admit rainbow decomposition. Two final bases work for all even $m\ge2$ outside characteristics 2 and 3, including the rank-six endpoint. Three work for $m=3r$, $r\ge2$, outside characteristics 2 and 5 (Section 6).
- **Ordinary decompositions.** Over all fields every dominant triple and every triple with two multiplicities at most six works. Among triples of minimum at most six, the outstanding all-field case here is $(5,9,9)$ in characteristics 2, 3 and 7. For $(11,11,11)$ the witnesses leave characteristics 2 and 3. Section 7 gives the finite census, exceptions and equal-pair conductors. The four-type family $(kt,b,c,d)$ works in arbitrary matroids for even $t=b+c+d$ and $k\ge1$. Odd prime equilaterals in general matroids, the sharp integral exponent for odd $m$, and Rota's full conjecture remain open.
- **Concrete placements and repair.** The later sections give ground-set singleton prefixes in rank-five sparse paving matroids, unimodular normal determinants for specified regular, graphic and cographic families, and positive-characteristic Frobenius dilations. They also prove a common-tight-flag repair bound of $\lfloor n/2\rfloor(n-1)$ swaps, sufficient sparse repair criteria for two minority rows, finite repair distances, and obstructions to local exchange rules.

## Reproducing the checks

Use Python 3.12 on a Unix-like system with `ps`, a C++17 compiler and cached Tectonic resources. The archive contains the source, PDF, verification programs and certificate data. It runs one computational stage at a time in a temporary directory. Both modes compile the manuscript offline with `SOURCE_DATE_EPOCH=1796601600` and compare the PDF bytes.

```sh
python3.12 -B verify.pyz --short
python3.12 -B verify.pyz --full
```

The short mode checks the rank-eleven, dimension-693 certificate, all 432 terms of the rank-five binary sum, the marked rank-seven integral witness, the sorted-hub signs and grouped distinct-basis identities. It recomputes 40 signed evaluations and 12 further evaluations for four families, compares all cuts on 692 incidence matrices, reconstructs 85 physical arrays in the flow suite, and checks the matroid and field census against the printed tables. It includes the unimodular minor bound and the uniform, Fano and Vamos weighted-rank counterexamples.

The full mode additionally evaluates the 1,332,000-term rank-seven sum, the dense rank-eleven masked determinants, extension-field checks, and the earlier exterior, sparse-paving, coefficient, repair and finite-matroid suites. It preserves the historical replay convention for the large rank-five GF(5) orbit census: its fixed reference output and independent count are checked. The source for regenerating that enumeration is also included in the historical suite. Add `--record FILE` to either command for a stage-by-stage record of commands, elapsed seconds, sampled process-tree RSS and results. The overall peak also includes the operating system's maximum child RSS. The cap is 400,000,000 bytes.

The [group and integer checks](verification/groups/), [flow and census checks](verification/flows/), [binary identities](verification/odd/) and [rank-seven marked certificate](verification/marked/prefix.json) can be inspected separately. Run `python3.12 -B verification/build_archive.py` to reproduce the archive from the checkout.

The short replay passed all 14 stages in 35.68 seconds with a peak of 280,412,160 bytes. The full replay passed all 43 stages in 237.27 seconds with a peak of 341,131,264 bytes. The [replay record](verification/replay.json) gives the command, elapsed time and peak memory for each stage.

| File | SHA-256 |
| --- | --- |
| Manuscript PDF | `dd4a87277cf172130579c1a245b3295684a00477b9d0b591eb1002c7f162c5ad` |
| Portable verifier | `3950cf264be468824d752e323ac2f1d926318450b61b578c441bb95dd47cbd05` |
