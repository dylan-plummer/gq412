"""Second implementation (from the 15 December 2026 review) of the kernel, moment and local checks
of Section 4. Standard library only, no solver."""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb
from fractions import Fraction as Q

def check_pairs():
    rows = [(S, p) for S in combinations(range(9), 3)
            for p in product([-1,1], repeat=3)]
    assert len(rows) == 672
    def features(S, p):
        z = dict(zip(S, p))
        return {(i,j,k): z[i]*z[j] for i,j,k in permutations(S)}
    F = [features(S,p) for S,p in rows]
    P = [a*b*c for _,(a,b,c) in rows]
    triples = [dict(zip(S,p)) for S,p in rows]
    seen = set()
    for u, v in product(range(672), repeat=2):
        S, T = rows[u][0], rows[v][0]
        z, w = triples[u], triples[v]
        h = len(z.keys() & w.keys())
        d = sum(z[i]*w.get(i, 0) for i in z)
        assert sum(x*F[v].get(k,0) for k,x in F[u].items()) == (d*d-h)*(h-2)
        assert d**3 == (3*h-2)*d+6*(S==T)*P[u]*P[v]
        seen.add((d,h))
    assert len(seen) == 10
    print('Gram feature and cubic expansion passed on all 672 x 672 signed pairs.')
    types = {(13,3,3,0,1)}
    for d,h in seen:
        for a in [0,1]:
            m = 4-4*a-d
            if m >= 0:
                types.add((m,d,h,a,0))
    good = [t for t in types if not t[3] or t[0] == 1]
    assert len(types) == 17 and len(good) == 13
    for m,d,h,a,delta in sorted(types):
        lhs = (4*m-13)*h*(1+d)
        assert lhs == 3*h+576*delta-d*h-4*d*d*h + 16*a*h*(m-1)
        assert m*m*d == (4-d)**2*d + 504*delta + 24*a + 8*a*(m-1)**2 + 32*a*(m-1)
        if a and m==1:
            assert h in [1,3]
    assert 192*3//comb(9,2) == 16
    assert 192+2*36*16**2//192 == 288
    assert 3*192+576 == 4*288
    assert -8*192 +504+39*24 == -6*16
    assert (3*192+48*3)//16 == 45 and (45-39)//2 == 3
    assert 144*(12+4) == 144**2//9 == 16**2*9
    print('Both moment identities passed on 17 types, including all four exceptional edge types.')

def check_local():
    pts = list(product(range(3), repeat=2))
    lines = [S for S in combinations(range(9),3)
             if all(sum(pts[i][c] for i in S)%3 == 0 for c in range(2))]
    assert len(lines) == 12
    assert len({p for S in lines for p in combinations(S,2)}) == 36
    def vec(S,p):
        z = dict(zip(S,p))
        return tuple(z.get(i,0) for i in range(9))
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def support(z):
        return tuple(i for i,x in enumerate(z) if x)
    rows = [vec(S,p) for S in lines for p in product([-1,1],repeat=3)]
    count = Counter()
    for z in rows:
        options = {u for u in rows if dot(z,u)==-1}
        for u,v in product(options, repeat=2):
            w = tuple(-a-b-c for a,b,c in zip(z,u,v))
            if w in options:
                n = sum(support(y)==support(z) for y in (u,v,w))
                assert n in [1,3]
                count[n] += 1
    assert count[3] > 0 and count[1] > 0
    print('Ordered zero-sum stars, allowing repeats, by number on central support:',dict(count))

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are active')
    check_pairs()
    check_local()
