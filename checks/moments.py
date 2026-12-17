"""Exact checks for Section 4 of the note (standard library only).

Written from the text of the note. Checks:
  1. on all ordered pairs of the 672 signed triples in Z^9: the Gram kernel of the
     features (Z_i Z_k |Z_l|) over ordered distinct (i,k,l) is (d^2-h)(h-2), and
     d^3 = (3h-2)d + 6[S_z=S_w] eps_z eps_w;
  2. the kernel P = 4m-13 from the centred letter vectors, and P = 3+48delta-16a-4d;
  3. on every pair type allowed by (4.1): the identity behind (4.4) and the expansion
     of <m^2 d>, with the extra terms 16<ah(m-1)> and 8<a(m-1)^2> when (4.2) fails;
  4. the constants of Lemmas 4.1, 4.2, 4.4 and of the final count;
  5. no Steiner triple system on 9 points (all 840 labelled ones) has a Pasch configuration;
  6. the local step of the proof of Theorem 1.1 over all signed triples on AG(2,3);
  7. Table 1: the linear constraints of Remark 5.1(1) have exactly one solution.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

assert __debug__, "run without -O"

# 1. signed triples -------------------------------------------------------------
TRIPLES = []
for S in combinations(range(9), 3):
    for sg in product((1, -1), repeat=3):
        v = [0] * 9
        for i, s in zip(S, sg):
            v[i] = s
        TRIPLES.append(tuple(v))
assert len(TRIPLES) == 672


def supp(v):
    return frozenset(i for i in range(9) if v[i])


def eps(v):
    p = 1
    for t in v:
        if t:
            p *= t
    return p


def feat(v):
    return {(i, k, l): v[i] * v[k] * abs(v[l])
            for i, k, l in permutations(range(9), 3) if v[i] and v[k] and v[l]}


FEAT = [feat(v) for v in TRIPLES]
for a, z in enumerate(TRIPLES):
    fz = FEAT[a]
    for b, w in enumerate(TRIPLES):
        d = sum(x * y for x, y in zip(z, w))
        h = len(supp(z) & supp(w))
        g = sum(c * FEAT[b].get(key, 0) for key, c in fz.items())
        assert g == (d * d - h) * (h - 2)
        assert d ** 3 == (3 * h - 2) * d + 6 * (supp(z) == supp(w)) * eps(z) * eps(w)
print("1. kernel (d^2-h)(h-2) and cube expansion: all 672^2 ordered pairs")

# 2. P = 4m - 13 -------------------------------------------------------------------
for l1, l2 in product(range(4), repeat=2):
    u = [Fr(2 * (i == l1)) - Fr(1, 2) for i in range(4)]
    v = [Fr(2 * (i == l2)) - Fr(1, 2) for i in range(4)]
    assert sum(x * y for x, y in zip(u, v)) == 4 * (l1 == l2) - 1

# pair types (m, h, j, a, delta) allowed by (4.1): m+d = 16 diag, 0 edge, 4 otherwise
TYPES = [(13, 3, 0, 0, 1)]
for h in range(4):
    for j in range(h + 1):
        d = h - 2 * j
        for a in (0, 1):
            m = -d if a else 4 - d
            if 0 <= m <= 13:
                TYPES.append((m, h, j, a, 0))
ONE = [t for t in TYPES if not t[3] or t[0] == 1]
for m, h, j, a, de in TYPES:
    d = h - 2 * j
    assert 4 * m - 13 == 3 + 48 * de - 16 * a - 4 * d
print("2. P = 4m-13 is the centred-letter kernel and equals 3+48delta-16a-4d on", len(TYPES), "types")

# 3. type identities ---------------------------------------------------------------
for m, h, j, a, de in TYPES:
    d = h - 2 * j
    P = 4 * m - 13
    # (4.4): P h (1+d) = 3h + 3dh + 48 delta h(1+d) - 4dh - 4d^2h + 16 a h (m-1)
    assert P * h * (1 + d) == 3 * h + 3 * d * h + 48 * de * h * (1 + d) - 4 * d * h - 4 * d * d * h + 16 * a * h * (m - 1)
    if de:
        assert h * (1 + d) == 12
    # m^2 d = (4-d)^2 d + 504 delta + a(24 + 32(m-1) + 8(m-1)^2)
    assert m * m * d == (4 - d) ** 2 * d + 504 * de + a * (24 + 32 * (m - 1) + 8 * (m - 1) ** 2)
    if a and m == 1:
        assert h in (1, 3)
print("3. moment identities on all", len(TYPES), "types (", len(ONE), "under (4.2) )")

# 4. constants ---------------------------------------------------------------------
assert 9 * 64 ** 2 == 192 * 192  # <h> = <d^2> = 192
assert 3 * 192 + 48 * 12 == 1152
assert 192 + Fr(2, 192) * Fr(576 ** 2, 36) == 288 and 1152 - 4 * 288 == 0
assert 16 * 0 - 8 * 192 + 504 + 39 * 24 == -96  # <(4-d)^2 d> + corrections = <d^3> - 96
assert Fr(6 * 16, 192) * 192 == 96
assert 12 * 144 + 4 * 144 == 2304 == Fr(144 ** 2, 9)
assert 3 * 192 + 48 * 3 == 720 and Fr(720, 16) == 45 and (45 - 39) / 2 == 3
assert 13 * 3 == 39 and 52 - 13 == 39 and 1 + 3 + 48 == 52
print("4. constants")

# 5. Steiner triple systems on 9 points ------------------------------------------
ALLT = list(combinations(range(9), 3))


def sts_all():
    out = []

    def rec(chosen, covered):
        free = [p for p in combinations(range(9), 2) if p not in covered]
        if not free:
            out.append(list(chosen))
            return
        i, k = free[0]
        for l in range(9):
            if l in (i, k):
                continue
            t = tuple(sorted((i, k, l)))
            pairs = set(combinations(t, 2))
            if pairs & covered:
                continue
            rec(chosen + [t], covered | pairs)
    rec([], set())
    return out


SYSTEMS = sts_all()
assert len(SYSTEMS) == 840
for sy in SYSTEMS:
    for four in combinations(sy, 4):
        pts = [p for t in four for p in t]
        if len(set(pts)) == 6 and all(pts.count(p) == 2 for p in set(pts)):
            raise AssertionError("Pasch configuration found")
print("5. none of the 840 labelled STS(9) contains a Pasch configuration")

# 6. local step on AG(2,3) ----------------------------------------------------------
PTS = list(product(range(3), repeat=2))
LINES = [t for t in ALLT if all(sum(PTS[i][c] for i in t) % 3 == 0 for c in range(2))]
assert len(LINES) == 12
AG = [v for v in TRIPLES if tuple(sorted(supp(v))) in LINES]
assert len(AG) == 96
for z in AG:
    nb = [w for w in AG if sum(x * y for x, y in zip(z, w)) == -1]
    nbset = set(nb)
    for w1, w2 in combinations(nb, 2):
        w3 = tuple(-x - y - t for x, y, t in zip(z, w1, w2))
        if w3 in nbset:
            assert supp(z) in (supp(w1), supp(w2), supp(w3))
print("6. every zero-sum star z+w1+w2+w3 (d=-1) on AG(2,3) has a w_k on the support of z")

# 7. Table 1 ------------------------------------------------------------------------
# unknown per-row counts; types (m,h,j) allowed under (4.2) and Lemmas 4.1-4.2
X = [(1, 3, 0), (1, 3, 2), (5, 3, 2), (3, 1, 0), (1, 1, 1), (5, 1, 1), (4, 0, 0)]
EDGE = {(1, 3, 2), (1, 1, 1)}
diag = (13, 3, 0)


def row(f):
    return [f(m, h, h - 2 * j, (m, h, j) in EDGE) for m, h, j in X], -f(13, 3, 3, False)


eqs = [
    ([1 if t[1] == 3 else 0 for t in X], 15),     # same support, 16 rows each
    ([1 if t[1] == 1 else 0 for t in X], 144),    # 3 coordinates x 3 other lines x 16
    ([1 if t[1] == 0 else 0 for t in X], 32),
    ([1 if t in EDGE else 0 for t in X], 39),     # valency in D
]
for f in (lambda m, h, d, e: m, lambda m, h, d, e: d,
          lambda m, h, d, e: (4 * m - 13) * h, lambda m, h, d, e: (4 * m - 13) * d * h):
    coef, rhs = row(f)
    eqs.append((coef, rhs))
eqs[4] = (eqs[4][0], 624 + eqs[4][1])  # row sum of m is 624 (13 positions x 48)

# exact Gauss-Jordan
M = [[Fr(c) for c in coef] + [Fr(r)] for coef, r in eqs]
n = len(X)
r = 0
piv = []
for c in range(n):
    p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
    if p is None:
        continue
    M[r], M[p] = M[p], M[r]
    M[r] = [x / M[r][c] for x in M[r]]
    for i in range(len(M)):
        if i != r and M[i][c] != 0:
            M[i] = [x - M[i][c] * y for x, y in zip(M[i], M[r])]
    piv.append(c)
    r += 1
assert r == n, "not determined"
assert all(all(x == 0 for x in M[i]) for i in range(r, len(M))), "inconsistent"
sol = {X[c]: M[i][n] for i, c in enumerate(piv)}
assert sol == {(1, 3, 0): 3, (1, 3, 2): 3, (5, 3, 2): 9, (3, 1, 0): 72,
               (1, 1, 1): 36, (5, 1, 1): 36, (4, 0, 0): 32}
print("7. Table 1 is the unique solution:", {k: int(v) for k, v in sol.items()})
