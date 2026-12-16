# Density tolerance for nine-dimensional simplices

[Read the paper](paper.md) · [Check the proof data](verify.py) · [Review the second calculation](audit_simplex.py)

Can a nine-dimensional simplex balance on just one facet if its material is slightly nonuniform? **No, even if the densest material is 13% denser than the least dense.** The bound holds for every nondegenerate shape and every measurable arrangement of the material. A stable facet is one whose relative interior contains the perpendicular projection of the center of mass.

The exact sufficient ratio of maximum to minimum density, ignoring sets of volume zero, is **191/169** (about 1.13018). This is a guarantee, not a proposed sharp threshold. The uniform case follows from [Papp et al.](https://arxiv.org/html/2302.04252v2) as explained in the paper.

## What the calculation establishes

The proof compares how far the center of mass must move for monostability with how far the density can move it. In barycentric coordinates, 100 times the squared displacement must exceed 0.0028, but the stated density ratio keeps it below 0.00275.

The accompanying ten-vector optimization has a different constant, between 0.002050755164 and 0.002050755165. Only one of the 719 rooted tree shapes can minimize it: a path rooted between arms of lengths five and four. Its trace-normalized minimizing Gram matrix is unique for the fixed labeling and has rank two. The proof uses sixteen extra projections on this path to obtain the stronger displacement bound.

## Reproduce the finite checks

From the repository root, using Python 3.10 or later:

```sh
python3 -IS verify.py
```

This takes only the Python standard library and the two supplied JSON files. It uses no solver, network access or floating-point arithmetic. Compare with [verification.txt](verification.txt). The checks cover all 362,880 parent maps, 735 positive-definite matrices, the planar witness, the projection cover, and the scalar identities and comparisons.

For the second implementation, use a fresh environment with Python 3.12 or later. The recorded run used Python 3.14.8, NetworkX 3.7 and SymPy 1.14.0.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python audit_simplex.py
```

Compare with [audit.txt](audit.txt). This calculation roots free trees and tests characteristic polynomials instead of leading determinants. Both programs use the same underlying data. They check the finite parts and algebra, not the entire written proof.

## Reading the data

- [certificates.json](certificates.json) contains the ten planar integer vectors under `example` and 719 records under `certificates`. Each record consists of a parent list and nine integer multipliers, in order of children 1 through 9. The root is 0.
- [directions.json](directions.json) contains records `[side, k, weights]`. Side 0 uses the ordered columns (u, v) in the paper, side 1 reverses them. The two redundant endpoints are omitted on side 1. Each record supplies nine multipliers on the exceptional path.
- Both sets of multipliers have denominator 10^15. Numerical semidefinite optimization was used to find candidates, not to certify signs. The two columns for the directional argument were chosen by rounding singular vectors of the planar witness. Only the explicit integers and the covering inequality enter the proof.

## Research process

Steve Altes and Remy Altes directed the research. Perplexity Computer developed the mathematical arguments, found the certificates, wrote the paper and verification programs, ran the computations, and conducted the initial self-review. That review was not independent.

This is a working paper, not a formal proof-assistant submission. No priority claim is made. Reports of errors, equivalent results under different normalizations and improvements to the sufficient ratio are welcome. Please identify the theorem or certificate and the revision you checked.
