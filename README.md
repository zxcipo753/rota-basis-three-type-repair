# Single-defect repair and three row types in Rota basis arrays

**Authors:** Qian Peng (corresponding author, `qianpeng@student.unimelb.edu.au`, ORCID [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485)) and Peiwei Wu (ORCID [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669))

**Current release:** `v4.0.0` (34 pages, dated 6 December 2026)  
**PDF:** `paper/main.pdf` (SHA-256 `e02ddc91974e4110b1014684e570b9e23d4a7b619e0ad54077a212546a2d2891`)  
**Portable verifier:** `verify.pyz` (SHA-256 `2ec620c31fbf21f3fe5efe825011137f19d5c9de461fb8f97d599b5b76cbb097`)

## Main results

- **All-field universal ambient prefix in dimension 7 (Theorem 5.6):** Given any two bases $A, B$ in dimension 7 over **every field** (including all finite and infinite fields of characteristic 2), three copies of each can be arranged in six rows so that *any* subsequent seventh basis of the ambient space completes the columns to seven bases. In characteristic 2, distinguishing the seventh column as a tensor factor and taking an exterior power in the first six yields a polynomial identity equating a sum of legal normal determinants to $(\det X)^3$ in $\mathbb{F}_2[X_{ij}]$. Combined with the integral alternating identity $8(\det X)^3 \in I_7$ (Theorem 5.2, which covers all odd dimensions $2m+1 \ge 5$ in characteristic $\ne 2$), this implies **`(\det X)^{12} \in I_7`** in the integral placement ideal. (Proposition 5.5 explains the need for a distinguished column by proving that full-slot alternation vanishes identically in characteristic 2 in odd dimension.)
- **All-field exact rainbow decompositions for three row types (Theorem 6.3, Corollaries 6.4 & 6.6):** Whenever two of three positive row multiplicities are at most `4` — including **`(a, 4, 4)` for every `a >= 1`** — an exact rainbow decomposition exists over **every field** (where all three bases may influence the placement, distinct from an ambient prefix). For `(a, s, s)` with `s = 5, 6, 7, 8, 9`, all-field decompositions are certified for all `a >= 22, 50, 58, 64, 110` respectively (plus individual `a = 2, 3` cases and `(4,5,5)`). For unequal multiplicities with $a \ge b+c$, $b \ge c$: covered unconditionally for $c \in \{2,3\}$, and for $c = 4$ for all $b \ge 11$ (leaving 8 finite pairs at smaller $b$).
- **Frobenius block dilation (Proposition 6.5):** In characteristic $p$, copying incidence sets $k = p^e$ times lifts any nonzero auxiliary coefficient for `(a,b,c)` to `(ka,kb,kc)` (up to sign, raised to the $k^2$-th power). In characteristic 2 this gives exact decompositions of **`(2^e a, 4·2^e, 4·2^e)`** for all $a \ge 1, e \ge 0$, and `(s p^e, s p^e, s p^e)` in characteristic $p$ for $s \in \{2,3,4\}$.
- **Rank-5 sparse paving matroids & single-defect repair (Proposition 5.10, §1–4):** Ground-set prefix for disjoint bases when at most 59 of 100 mixed 4-subsets have enlarged closure (in particular $\le 19$ circuit-hyperplanes); single-defect repair in at most $\lfloor n/2 \rfloor (n-1)$ within-row transpositions for arbitrary matroids sharing a full tight flag, and general repair for $\le 2$ exceptional edges or $n > 3\Delta(F)$.
- **Open scope:** Universal characteristic-2 ambient prefixes for odd dimensions $\ge 9$, the minimal integral exponent of $\det X$ in $I_7$, the general single-defect repair threshold $n > 2\Delta(F)$, and unrestricted Rota's basis conjecture remain open.

## Standalone verification

`verify.pyz` is a self-contained archive containing the manuscript source, finite certificates (`prefix.json`, `coefficients.json`), dual Python and C++17 implementations of the new algebraic checks, and the inherited fast verification suites. Run serially (requires Python 3.10+, a C++17 compiler, and cached Tectonic for the final reproducible-PDF stage):

```bash
python3 -B verify.pyz --short
```

All **12/12** top-level stages pass serially (peak RSS ~330.4 MiB / 346.5 MB). *(Note: `verification/` retains the earlier standalone baseline scripts for transparency; use root `verify.pyz` for the complete `v4.0.0` verification.)*

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, posed the single-defect repair and three-row-type Rota basis array problems, directed the proof strategy, and take responsibility for the content of the paper. AI assistants (Codex and Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
