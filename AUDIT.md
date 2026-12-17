# Audit of the revised proof (15 Dec 2026)

On 15 December 2026 an independent review of version 1.0 proposed a shorter proof of a stronger statement (Theorem 1.1:
a vertex with neighborhood 13K4 forces an exterior edge with m != 1). Sections 4-5 of the note now carry that proof;
Sections 2-3 (projection, signed triples) are unchanged apart from wording. The old certificate (Proposition 4.1), the
line lemma and the sign-class count are no longer used, and their checkers were removed.

Verdict: no error found. Every step was re-derived by hand (D. Plummer with Claude Opus 5.5):
- (4.1) and the reading m+d = 16/0/4; cells C_y have 48 vertices and are cubic; sum of m over the 39 exterior edges
  at z is 39, so m != 1 somewhere at z gives both m = 0 and m >= 2 at z.
- Kernels: P = 4m-13 from centred letter vectors (2e - 1/2); (1+d), m^2 d, P h (1+d) are products of kernels;
  <d> = 0, <h> = <d^2> = 192; P = 3 + 48 delta - 16a - 4d.
- Lemma 4.1: (4.4) expands to 1152 - <dh> - 4<d^2h>; features (Z_i Z_k |Z_l|) give (d^2-h)(h-2); <h^2> >= 288 by
  Cauchy-Schwarz on n_ik; equality gives <dh> = 0, n_ik = 16, <Ph> = <Pdh> = 0.
- Lemma 4.2: diagonal correction 504, edge correction 24 x 39; d^3 = (3h-2)d + 6[S=S'] eps eps'; n_S <= 16.
- Lemma 4.3 (Pasch): the six "two outside points" triples are distinct but only three outside pairs exist.
- Lemma 4.4: 1^T V = 0 from the y-column of W; trace identity 2304; V^T V = 16I, U^T V = 0, LV = -V.
- Proof of Theorem 1.1: cancellation on S_z forces distinct supports meeting S_z in distinct points; outside entries
  pair up between different w_k (STS: distinct supports share <= 1 point) -> Pasch; 13 distinct same-support
  neighbors; <Ph> = 0 gives <ah> = 45 and <a[h=3]> = 3.
- Section 5: GQ point graph has 13K4 neighborhoods and m = 1 on exterior edges (no triangles, unique point of the
  line collinear with x).
- Remark 5.1(1): Table 1 is forced (we solved the system by hand and in `checks/moments.py`); the extra terms
  16<ah(m-1)>, 8<a(m-1)^2> and the cell identity 4 sum a(m-1) re-derived.
- Remark 5.1(3) converse: T^2 = 48T + 1872J, row of K has sum 156, squared length 168, diagonal 4; off-diagonal
  entries 0/1; A_D^2 + 10A_D + T = 39I + 13J and A_D W = 12J - 9W re-derived; all blocks of A^2 = 39I - 10A + 13J checked.
- Remark 5.1(4): 5-clique outside-neighbor count; edge on a 5-clique has m = 1 (x has one neighbor on the clique);
  common neighbor y1 with 13K4 neighborhood would put zw on a 5-clique.
- The review's concern about Makhnev's Lemma 3.8 (a count of points hit by a 4-clique plus a vertex gives
  n_2 + 3 n_3 = 22, not an exact-two count) could not be resolved from the accessible text, so the independence-number
  sentence citing Makhnev was removed; the references to Makhnev and to Haemers (only used there) were dropped.

Finite checks: `checks/moments.py` (written from the note), `checks/review_check.py` (the review's implementation),
`checks/lp/lp_exact.py` (exact feasibility of Table 1 and of a witness without (4.2)); all pass.

---

# Audit of the GQ(4,12) proof (29 Nov 2026; numbering updated 30 Nov 2026)

This audit was made on an earlier working note (not included). The proof now lives in `paper/gq412.tex`
(D. Plummer and A. Kovaľ). Correspondence of numbering, working note -> writeup:
- Lemma 2.1 (norm >= 50) -> Lemma 1.1; Theorem 2.2 (signed triples) -> Theorem 2.1;
- Corollary 3.1 (line types) -> Lemma 3.1; Theorem 4.1 (certificate) -> Proposition 4.1 and Corollary 4.2;
- the final step -> Theorem 5.1; Theorem 2.3 (converse for a 13K4 neighborhood) -> Remark 5.2(3).
The presentation points below were applied in the writeup, together with A. Kovaľ's suggestions of 30 Nov 2026.
The sections below keep the numbering of the working note; use the correspondence above.
A. Kovaľ independently audited the proof by hand and recomputed the finite steps with his own code (30 Nov 2026),
with Claude models (Opus and Fable). This audit and `checks/independent_check.py` were also made with a Claude model
(D. Plummer with Claude), so the two checks are independent in procedure and code, not in model family.

Verdict: no error found in the proof of Theorem 5.1 of the writeup (no GQ of order (4,12) or (12,4)). Every step re-derived by hand;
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
  Cauchy-Schwarz step; STS(9) step; final count (<= 12 same-support neighbors vs 13 lines).

## Computational checks (`checks/independent_check.py`, exact rationals, stdlib)
- Identity (cert) on all 13 types; y.<U> = 5376.
- Kernel features F1..F4 against all 672 signed triples (and 3000 random pairs); P, Q as simplex-kernel sums.
- AG(2,3) = STS(9) has 0 Pasch configurations.

## Independent LP (`checks/lp/`: lp13k4*.py, lp_ctrl.py)
These LPs are solved in floating point (HiGHS via scipy); A. Kovaľ re-solved them in exact arithmetic (30 Nov 2026).
`lp13k4b.py` checks that the eigenspace order of `qtri.npy` (written by `lp13k4.py` from a seeded random element)
matches the listed dimensions before it uses the rows 0, 1 and 8.
Full Delsarte LP on H(13,4) x (signed-triple scheme on Z^9, 10 classes, eigenspace dims 9,8,27,216,84,180,48,63,36,1)
with OA strength 2, Z^T 1 = 0, equal column supports, Z^T Z = 64 I, W^T Z = 0.
- With the GQ condition (adjacent exterior points agree in exactly one position): <[h=2]> = 0 and <[h>=2]> = 16 forced,
  reproducing the note's key bound by a different certificate.
- WITHOUT it (arbitrary srg(245,52,3,13), root with neighborhood 13K4): LP FEASIBLE; adjacent pairs with m != 1 can
  have mass up to 24 (floating point; not recomputed exactly), <[h=2]> up to 60.3 (exactly 2112/35 in Kovaľ's exact
  re-solve). So the 2-point method alone does not exclude a 13K4 root in a general graph.

## Presentation points
1. Thm 2.2, det-2 case: state that the nonzero discriminant class has norm 1/2 (nondegeneracy).
2. Corollary 4.2: "has an edge on no five-clique" reads ambiguously; suggest "not every edge lies in a 5-clique".
   Its first part rests on Makhnev (2002), which we have not checked.
3. Sec 5 "surviving cube" paragraph stops at "at most three distinct s_p"; it is a restriction, not an exclusion
   (the note says so in its scope paragraph).
4. Authorship line is still "Working note for discussion".

## A. Kovaľ's check of the revised proof (17 Dec 2026)

From the text of the revised version, taking Theorem 3.1 and (1) as given, A. Kovaľ re-derived Sections 4 and 5 by hand
and found no gap. His separately written program (exact integer arithmetic) checked the kernel formula for
(d^2-h)(h-2) and the expansion of d^3 on all 451,584 ordered pairs of the 672 signed triples, the absence of Pasch
configurations in all 840 labeled STS(9), the local step of Theorem 1.1 over all signed triples on AG(2,3) (1,824
zero-sum configurations, each with some w_k on S_z), and Table 1 as the only solution of the constraints of
Remark 5.1(1). The two-point program was not re-run. He notes that the local step needs the Steiner condition of
Lemma 4.2 (without it, 960 of 1,051 configurations for one z fail) but not the constant epsilon.
His six wording points (Lemma 4.4 trace terms, Lemma 4.2 cited at the first use, the 13-neighbor sentence,
Remark 5.1(3) and (4) details, date) were applied, and his sentence was added to the Checks section.
