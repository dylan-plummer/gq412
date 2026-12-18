# gq412

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25393020.svg)](https://doi.org/10.5281/zenodo.25393020)

Note and checks for

> D. Plummer and A. Kovaľ, *There is no generalized quadrangle of order (4,12)*, version 1.0, 17 December 2026, [doi:10.5281/zenodo.25393020](https://doi.org/10.5281/zenodo.25393020).

A generalized quadrangle of order (4,12) would have a point graph srg(245,52,3,13) in which every neighborhood is 13K₄.
The note proves a stronger local statement: if a vertex x of an srg(245,52,3,13) has neighborhood N = 13K₄, then some
edge outside {x} ∪ N does not have exactly one common neighbor in N. Projecting the (−13)-eigenspace away from x and N
leaves 192 vectors spanning a rank-9 integral lattice; they are signed triples in Z⁹. Under the one-agreement condition,
two moment inequalities put their supports on AG(2,3), each line 16 times, and a trace identity on each cell (the 48
exterior neighbors of a point of N) gives every exterior vertex at least 13 same-support neighbors, against 3 on
average. In the point graph of a quadrangle every exterior edge has exactly one agreement, so there is no generalized
quadrangle of order (4,12) or (12,4). The strongly regular graph row (245,52,3,13) itself remains open.

## Contents

| path | contents |
|---|---|
| `paper/` | `gq412.tex` and the compiled `gq412.pdf` |
| `paper/figures/` | `mkfigs.py` writes the two TikZ figures (the picture at x and its cells; the local step on AG(2,3) and the excluded Pasch configuration) and checks that the drawn signed triples sum to zero (standard library) |
| `checks/moments.py` | exact checks of Section 4, written from the note: the kernel (d²−h)(h−2) and the expansion of d³ on all 672² pairs of signed triples, the moment identities on all pair types, the constants, no Pasch configuration in any of the 840 labelled Steiner triple systems on 9 points, the local step over all signed triples on AG(2,3), and uniqueness of Table 1 (standard library) |
| `checks/review_check.py` | a second, independently written implementation of the kernel, moment and local checks (standard library) |
| `checks/lp/lp_exact.py` | exact feasibility of Table 1, and of a witness without the one-agreement condition, for the two-point linear program on H(13,4) × (signed triples in Z⁹) (standard library) |
| `checks/lp/` (other files) | the same program in floating point: `lp13k4.py` builds the eigenmatrix `qtri.npy`, `lp13k4b.py` solves it for an arbitrary srg(245,52,3,13) with a 13K₄ neighborhood (feasible), `lp_ctrl.py` adds the one-agreement condition (forces ⟨[h=2]⟩ = 0 and ⟨[h≥2]⟩ = 16); NumPy and SciPy |
| `AUDIT.md` | our audits of the proof |

A. Kovaľ's independent audit and recomputation are described in the note; his code is not part of this repository.

The proof of Theorem 1.1 (Section 4) was found by GPT 6.3 Astra (OpenAI) during a review of an earlier version, which
used an exact two-point certificate and the lines of the quadrangle; it also wrote `checks/review_check.py` and
`checks/lp/lp_exact.py`. Claude Opus 5.5 (Anthropic) audited the proof, wrote `checks/moments.py` and drafted the note.

## Run

```
(cd checks && python3 moments.py && python3 review_check.py)
(cd checks/lp && python3 lp_exact.py)
(cd checks/lp && python3 lp13k4.py && python3 lp13k4b.py && python3 lp_ctrl.py)
(cd paper && python3 figures/mkfigs.py && pdflatex gq412 && pdflatex gq412)
```

## License

CC BY 4.0 (`LICENSE`, `LICENSE-CC-BY-4.0.txt`).
