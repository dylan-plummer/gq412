# Audit of the GQ(4,12) proof (29 Nov 2026; numbering updated 30 Nov 2026)

This audit was made on the working note an earlier working note (not included). The proof now lives in `paper/gq412.tex`
(D. Plummer and A. Kovaľ). Correspondence of numbering, working note -> writeup:
- Lemma 2.1 (norm >= 50) -> Lemma 1.1; Theorem 2.2 (signed triples) -> Theorem 2.1;
- Corollary 3.1 (line types) -> Lemma 3.1; Theorem 4.1 (certificate) -> Proposition 4.1 and Corollary 4.2;
- the final step -> Theorem 5.1; Theorem 2.3 (converse for a 13K4 neighborhood) -> Remark 5.2(3).
The presentation points below were applied in the writeup, together with A. Kovaľ's suggestions of 30 Nov 2026.
A. Kovaľ independently audited the proof by hand and recomputed the finite steps with his own code (30 Nov 2026).

Verdict: no error found in the proof of Theorem 4.1 (no GQ of order (4,12) or (12,4)). Every step re-derived by hand;
the finite steps re-checked with independent code (`checks/independent_check.py`, `checks/lp/`; written without the working note's checker).

## Hand checks
- Sec 1: G = 3I - A + J/5 = 16 E_{-13}; norms 16/5, -4/5, 1/5; projections p_i = u_i + u_x/4, q_z = u_z - u_x/16;
  Gram blocks 3I - A_H, 3I - A_D + 3J/16, 1/4 - [i~z]; component balance; rank R = c - 4; R^2 = 16R.
- Sec 2: R = 3I - A_D + J - WW^T/4, so B = 4R as stated, B^2 = 64B, B_zz = 3, W^T B = 0.
  Lemma 2.1 (norm >= 50) correct.
- Thm 2.2: Smith-form argument (h_i (VU)_ii = 64) gives det a power of 2; isotropic reduction to det 1 or 2
  (for det 2 the discriminant norm is 1/2 by nondegeneracy - worth one sentence); gluing with A_1; root complements in
  Z^10 and E8+Z^2 give exactly Z^8+A_1, E7+Z^2, E8+A_1; exclusions (even; 192 vs 64; 192 vs 128; f of norm 32 < 50) correct.
- Thm 2.3 (converse): all block identities re-derived (A_D W = 12J - 9W, W A_H = J - W, N,N block, root blocks;
  spectrum 39, -9, -13, 3 of A_D).
- Sec 3: line types (case analysis complete; three pairwise-opposite signs impossible).
- Sec 4: type list complete (13 types); moments <a,m,d,md,h,delta> = (39,624,0,0,192,1); averaging and
  Cauchy-Schwarz step; STS(9) step; final count (<= 12 same-support neighbours vs 13 lines).

## Computational checks (audit_gq412.py, exact rationals, stdlib)
- Identity (cert) on all 13 types; y.<U> = 5376.
- Kernel features F1..F4 against all 672 signed triples (and 3000 random pairs); P, Q as simplex-kernel sums.
- AG(2,3) = STS(9) has 0 Pasch configurations.

## Independent LP (lp13k4*.py, lp_ctrl.py)
Full Delsarte LP on H(13,4) x (signed-triple scheme on Z^9, 10 classes, eigenspace dims 9,8,27,216,84,180,48,63,36,1)
with OA strength 2, Z^T 1 = 0, equal column supports, Z^T Z = 64 I, W^T Z = 0.
- With the GQ condition (adjacent exterior points agree in exactly one position): <[h=2]> = 0 and <[h>=2]> = 16 forced,
  reproducing the note's key bound by a different certificate.
- WITHOUT it (arbitrary srg(245,52,3,13), root with neighbourhood 13K4): LP FEASIBLE; adjacent pairs with m != 1 can
  have mass up to 24, <[h=2]> up to 60.3. So the 2-point method alone does not exclude a 13K4 root in a general graph.

## Presentation points
1. Thm 2.2, det-2 case: state that the nonzero discriminant class has norm 1/2 (nondegeneracy).
2. Corollary 4.2: "has an edge on no five-clique" reads ambiguously; suggest "not every edge lies in a 5-clique".
   Its first part rests on Makhnev (2002), which we have not checked.
3. Sec 5 "surviving cube" paragraph stops at "at most three distinct s_p"; it is a restriction, not an exclusion
   (the note says so in its scope paragraph).
4. Authorship line is still "Working note for discussion".
