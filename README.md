# A counterexample to Donkin's tilting module conjecture in type A

**Qian Peng and Peiwei Wu** · v1.0.1 · December 29, 2026

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Verifier](verify.py) · [Checksums](SHA256SUMS.txt)

Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## The obstruction in rank five

Write weights in fundamental weight coordinates, so that $01010$ denotes $(0,1,0,1,0)$. For $G=\mathrm{SL}_6$ in characteristic three, Theorem 1 gives the following decomposition over the first Frobenius kernel with its torus.

$$
T(43434)|_{G_1 T}
\simeq \widehat Q_1(01010)\oplus\widehat Q_1(22022)^{\oplus 2}.
$$

Both extra summands have zero Frobenius shift. Their contribution to the dimension is $2\cdot286978140=573956280$.

| Module | Dimension |
| --- | ---: |
| $\widehat Q_1(01010)$ | 88,963,223,400 |
| $\widehat Q_1(22022)$ | 286,978,140 |
| $T(43434)$ | 89,537,179,680 |

Of the two independent maps from $L(22022)$ to $T(43434)$, only a one-dimensional subspace extends across $\Delta(22422)$. Consequently

$$
\dim\operatorname{Ext}^1_G\bigl(\Delta(22422)/L(22022),T(43434)\bigr)=1.
$$

The costandard module $\nabla(22422)$ has no good $(3,1)$-filtration, although $\mathrm{St}_1\otimes\nabla(22422)$ has a good filtration.

Theorem 2 determines the rank threshold in type $A_n$ for every $r\ge 1$. The conjecture holds in characteristic three exactly for $n\le 4$. These are also exactly the ranks where it holds for every prime. At rank five it holds in characteristic two. Section 8 gives explicit counterexamples to both the tilting assertion and the reverse filtration implication for every $n\ge 5$ and every $r\ge 1$ in characteristic three. The theorem leaves the general lifting question of Humphreys and Verma open.

## Reproduce the finite calculations

From this directory, run the following command with Python 3.8 or later. The verifier uses only the standard library and requires no network access, external tables or input files. Leave assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
```

A successful run ends with `PASS` and exits with status 0. The intermediate counts correspond to the following parts of the paper.

| Manuscript | Check |
| --- | --- |
| Sections 3 and 5 | At $00200$, the PBW space has dimension 1,282 and the simple weight space has dimension 424. The ranks $(r_a,h_a,g_a,f_a)$ are $(62,56,54,5)$. |
| Section 5.1 | The linkage component has 187 highest weights, 113 up to diagram reversal, and 9,112 sections. Its dimension is 973,429,850,880. |
| Sections 5.2 and 5.3 | Removing 54 copies and the six diagonal weights leaves two extra summands. The two character subtractions agree coefficient by coefficient. |
| Section 6 | The rational target has dimension 57 and the image has dimension 56. Removing 55 dimensions from each leaves 2 and 1. |
| Section 7 | Seven cases in ranks three through five give 62 matrix tests up to diagram reversal. Each satisfies $h_y=r_y-f_y$. |
| Section 9 | A second elimination over the field of three elements checks the decisive ranks using the same underlying matrices. |

The script verifies finite ranks, character arithmetic and enumerations. The representation-theoretic interpretation of those ranks, the extension argument, the induction on rank and the passage to higher kernels are proved in the manuscript. The negative calculation uses one restricted highest weight and the full linkage component it requires.

## Stage-1 Lean 4 certificate

The companion `Donkin` project verifies ranks of explicit matrices over the field of three elements. At $00200$ it distinguishes the 56-dimensional image from the 57-dimensional target and proves that their quotient has dimension one. It also verifies the two-sided pairing rank 54, the diagonal and scalar dimensions 6 and 1 in the adjoint calculation, and the integer character subtractions.

The bundle’s `SCOPE.md` maps the exported statements to the paper. Python generates the entries from divided powers, changes coordinates, checks the 187-weight comparison and runs the positive cases. Theorems 1–2 and Lemmas 3–6, including the interpretation of the ranks as multiplicities and the passage to higher kernels, remain outside the formalization.

## Build and cite

Run the following command in this directory to rebuild the PDF with Tectonic. The bibliography is included in the source.

```sh
tectonic main.tex
```

Please cite Qian Peng and Peiwei Wu, *A counterexample to Donkin's tilting module conjecture in type A* (2026). The [citation metadata](CITATION.cff) includes the preferred article citation. The manuscript and accompanying calculations are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
