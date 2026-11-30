# gq412

Note and checks for

> D. Plummer and A. Kovaľ, *There is no generalized quadrangle of order (4,12)*, draft of 30 November 2026.

A generalized quadrangle of order (4,12) would have a point graph srg(245,52,3,13). Projecting the (−13)-eigenspace
away from a point and its neighbors leaves 192 vectors that span a rank-9 integral lattice; they are signed triples in
Z⁹. An exact two-point certificate forces their supports onto AG(2,3), each line 16 times, and the lines of the
quadrangle then ask for 13 same-support collinear points where the signs allow only 12. So there is no generalized
quadrangle of order (4,12) or (12,4). The strongly regular graph row (245,52,3,13) itself remains open.

**Status: draft. Not public yet.**

## Contents

| path | contents |
|---|---|
| `paper/` | `gq412.tex` and the compiled `gq412.pdf` |
| `checks/certificate.py` | exact check of the certificate of Proposition 4.1 on all 13 pair types, the five kernel formulas on all 672 signed triples, the normalized Steiner systems on 9 points and the sign multiplicities (standard library) |
| `checks/independent_check.py` | an independently written exact check of the same identity, kernels and the absence of Pasch configurations in AG(2,3) (standard library) |
| `checks/lp/` | the full two-point linear program on H(13,4) × (signed triples in Z⁹): `lp13k4.py` builds the eigenmatrix `qtri.npy`, `lp13k4b.py` solves the program for an arbitrary srg(245,52,3,13) with a 13K₄ neighborhood (feasible), `lp_ctrl.py` adds the quadrangle condition (forces ⟨[h=2]⟩ = 0 and ⟨[h≥2]⟩ = 16); floating point, NumPy and SciPy |
| `AUDIT.md` | our audit of the proof |

A. Kovaľ's independent audit and recomputation are described in the note; his code is not part of this repository.

## Run

```
cd checks && python3 certificate.py && python3 independent_check.py
cd checks/lp && python3 lp13k4.py && python3 lp13k4b.py && python3 lp_ctrl.py
cd paper && pdflatex gq412 && pdflatex gq412
```

## License

CC BY 4.0 (`LICENSE`, `LICENSE-CC-BY-4.0.txt`).
