# Circulant polynomials without positive coefficients and Lehmer's number

Preprint of 12 December 2026, **not refereed**. Paper: https://doi.org/10.5281/zenodo.25125829 . This repository: https://github.com/elezior/salem-circulant-lehmer .

Author: Timothy Alec Salem (independent researcher). Written with the assistance of an AI system (Claude,
Anthropic), under the author's direction.

## Result

Let `q >= 2` and let `w` be an even function on `Z/q` with non-negative integer values, `w(0) = 0`,
`sum w(a) >= 3`, such that `sum_a w(a) cos(2 pi k a / q) <= 2` for all `k != 0`. Then the root `tau > 1` of

    Psi(z) = z^q + 1 - sum_{0<a<q} w(a) z^a

is at least Lehmer's number 1.17628..., for any number of terms and any size of the coefficients
(Theorem 1). Every such polynomial comes from Salem's construction with exponent 2 (Proposition 2, valid for
all signs). The same argument settles the analogous family in the borderline case of Salem's construction
(Theorem 3). Together: 341 of the 576 known pairs with exponent 2 and Salem number at most 1.3.

This answers, for polynomials without positive coefficient, Question 19 of the preprint
"Salem's construction, root lattices and circulant polynomials" (doi:10.5281/zenodo.25122079).

## Files

- `salem_unsigned.pdf`, `salem_unsigned.tex`: the paper (8 pages).
- `code/`: the programs. Run them from inside `code/` with Python 3.12, python-flint 0.9.0 and numpy.

| Program | What it checks |
|---|---|
| `unsigned_check.py` | Lemmas 5(b), 6 and 7 of the paper on 668 polynomials (264 762 instances of Lemma 7) |
| `unsigned_lemma_direct.py` | the two inequalities in the proof of Lemma 7, straight from the definition, random sets |
| `unsigned_tables.py` | Lemma 9 and the constants of Section 4, exact arithmetic |
| `unsigned_check2.py QMAX WMAX` | exhaustive list of all admissible functions `w <= WMAX` for `q <= QMAX`; smallest roots |
| `unsigned_converse_check.py` | Proposition 2 on 833 polynomials |
| `psi_all_types.py` | the sequence `psi(n)` for the 576 pairs with exponent 2; counts by type |
| `unsigned_typeB_check.py` | the statements used for Theorem 3 on the 66 pairs concerned |
| `mixed_structure.py` | the reflection group attached to the polynomials with a positive coefficient (Remark 11) |

`lattice_view.py`, `check_powers.py`, `check_levels_of_powers.py`, `salem_m.py`, `moments.py` are helper modules
from the earlier repositories; `code/out/` holds the input data (pairs and polynomials from the earlier
preprints) and the files written by the programs.

- `logs/`: the outputs of a complete run of all programs in this folder (12 December 2026); all checks
  passed, all `stderr_*.txt` files are empty.

## Lean

The arithmetic steps of the proof (the count of triangles, the last step of the local lemma, the polynomial of the
local lemma at all escape states, the numerical constants, the two final contradictions) are checked in Lean 4 in
the file `SalemLean/Unsigned.lean` of https://github.com/elezior/salem-lean . The theorem itself is stated there as
a definition (`UnsignedStatement`); its proof is not formalized as a whole.

## Licence

Code: Apache-2.0. Paper: CC BY 4.0.
