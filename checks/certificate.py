"""Exact two-point certificate for a generalized quadrangle of order (4,12).

Uses Gram kernels of explicit indicator and sign features.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


def choose(n, r):
    return comb(n, r) if 0 <= r <= n else 0


def data(m, h, j):
    dot = h-2*j
    first = 4*m-13
    second = 9*choose(m,2) - 3*m*(13-m) + choose(13-m,2)
    # Residual of pair incidence after removing constant and point effects.
    pair = choose(h,2) - F(1,4) - F(4,7)*(h-1)
    # Fourier sign sums on one common coordinate or two.
    sign2 = (dot**2-h)//2
    kernels = (pair, sign2*(h-2-F(1,7)), first*(h-1),
               first*dot*(h-1-F(1,2)), second*dot)
    moments = (1, int(m+dot==0), m, choose(m,2), dot, dot**2,
               m*dot, int(m+dot==0)*m, h, int(m==13))
    return moments, kernels


TYPES = [(13,3,0)] + [(m,h,j) for m in range(14) for h in range(4) for j in range(h+1)
                       if m+h-2*j == 4 or (m==1 and m+h-2*j == 0)]
TOTALS = (192,39,624,936,0,192,0,39,192,1)


def find_certificate():
    import numpy as np
    from scipy.optimize import linprog
    vals = [data(*u) for u in TYPES]
    eq = np.array([v[0] for v in vals],dtype=float).T
    kernels = np.array([v[1] for v in vals],dtype=float).T
    target = np.array([float(h>=2) for m,h,j in TYPES])
    opt = linprog(-target,A_eq=eq,b_eq=TOTALS,A_ub=-kernels,b_ub=np.zeros(5),
                  bounds=(0,None), method='highs')
    assert opt.success
    co = tuple(F(float(-x)).limit_denominator(100000) for x in opt.eqlin.marginals)
    pos = tuple(F(float(-x)).limit_denominator(100000) for x in opt.ineqlin.marginals)
    print("upper bound",-opt.fun,co,pos)
    for t in TYPES:
        m,h,j=t
        moments, kernels = data(*t)
        print(t,sum(a*b for a,b in zip(moments,co))-sum(a*b for a,b in zip(kernels,pos))-int(h>=2))
    return co, pos


def verify_certificate():
    # Integer numerators, common denominator 336.
    coefficients = (0, -7292, -63, 0, -4611, 0, 976, 0, 1200, 98676)
    positive = (2352, 2688, 336, 336, 14)
    assert len(set(TYPES)) == 13 and min(positive) > 0
    assert sum(a*b for a,b in zip(coefficients,TOTALS)) == 336*16
    for m,h,j in TYPES:
        moments,kernels = data(m,h,j)
        slack = (sum(a*b for a,b in zip(coefficients,moments))
                 -sum(a*b for a,b in zip(positive,kernels)) - 336*int(h>=2))
        assert slack == (1344 if (m,h,j) in ((3,3,1),(7,3,3)) else 0)
    print("13 rational inequalities verified. The upper bound is exactly 16.")


def explicit_features(s):
    # Integer-scaled Euclidean features. Divisors are 84, 7, 3, 4, 1.
    support = [int(x!=0) for x in s]
    pairs = list(combinations(range(9),2))
    pair_center = [84*support[a]*support[b]-7-8*(3*(support[a]+support[b])-2)
                   for a,b in pairs]
    pair_sign = [s[a]*s[b]*(7*support[i]-1)
                 for a,b in pairs for i in range(9) if i!=a and i!=b]
    point_center = [3*v-1 for v in support]
    point_sign = [s[a]*(4*support[i]-1) for a in range(9) for i in range(9) if i!=a]
    return (pair_center,pair_sign,point_center,point_sign,s)


def verify_kernels():
    from itertools import product
    ref = (1,1,1,0,0,0,0,0,0)
    features = explicit_features(ref)
    seen = 0
    for support in combinations(range(9),3):
        for signs in product((-1,1),repeat=3):
            row = [0]*9
            for i,v in zip(support,signs):
                row[i]=v
            other = explicit_features(row)
            prod = [F(sum(x*y for x,y in zip(a,b)),den**2)
                    for a,b,den in zip(features,other,[84,7,3,4,1])]
            h = sum(i<3 for i in support)
            j = sum(row[i]<0 for i in range(3))
            for m in range(14):
                alphabet_dots = [3]*m+[-1]*(13-m)
                p1 = sum(alphabet_dots)
                p2 = sum(x*y for x,y in combinations(alphabet_dots,2))
                assert tuple(a*b for a,b in zip(prod,(1,1,p1,p1,p2))) == data(m,h,j)[1]
            seen+=1
    print("Verified five Gram kernel formulas on", seen, "signed triples at all 14 agreements.")


def verify_steiner_and_signs():
    # Fix the four blocks through 0 by relabelling the other sites.
    blocks = list(combinations(range(9),3))
    fixed = [(0,1,2),(0,3,4),(0,5,6),(0,7,8)]
    pairs = {b:set(combinations(b,2)) for b in blocks}
    available = set(combinations(range(9),2)).difference(*(pairs[b] for b in fixed))
    completions = 0

    def complete(chosen, remaining):
        nonlocal completions
        if not remaining:
            assert len(chosen)==12
            assert all(len(set().union(*map(set,four)))>6 for four in combinations(chosen,4))
            completions+=1
            return
        next_pair = min(remaining)
        for b in blocks:
            if next_pair in pairs[b] and pairs[b]<=remaining:
                complete(chosen+[b],remaining-pairs[b])

    complete(fixed,available)
    assert completions==8
    eligible = []
    for i in range(17):
        for j in range(17-i):
            for k in range(17-i-j):
                l = 16-i-j-k
                if i+j-k-l==i-j+k-l==i-j-k+l==0:
                    eligible.append((i,j,k,l))
    assert eligible == [(4,4,4,4)]
    print("Checked all eight normalized Steiner systems and the four sign multiplicities.")


if __name__ == "__main__":
    verify_certificate()
    verify_kernels()
    verify_steiner_and_signs()
