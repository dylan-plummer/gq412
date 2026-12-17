"""Exact primal witnesses for the LP in Remark 5.2, using Python's standard library.

For a Hamming character of weight k, test the PSD of
  sum_t x_t K_k(13-m(t)) A_(h,j) / valency(h,j)
on the 672 signed triples. Signed permutations act transitively. Any
nonzero spectral projection of this invariant matrix has constant positive
diagonal. Its column through a fixed triple is constant on the ten orbits
of the triple stabilizer. Thus it suffices to test the compression to
the ten indicator vectors of these orbits. Use exact LDL elimination.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb

def triple(S, p):
    z = [0]*9
    for i,v in zip(S,p):
        z[i] = v
    return z

def relation(z,w):
    a = [u*v for u,v in zip(z,w)]
    return 9-a.count(0), a.count(-1)

def K(k,m):
    return sum((-1)**i*3**(k-i)*comb(13-m,i)*comb(m,k-i) for i in range(k+1))

def psd_rank(B):
    n = len(B)
    assert B == [list(c) for c in zip(*B)]
    r = 0
    for i in range(n):
        v = B[i][i]
        assert v >= 0
        if v == 0:
            assert all(t==0 for t in B[i][i:])
            continue
        r += 1
        for j in range(i+1,n):
            for l in range(i+1,n):
                B[j][l] -= B[j][i]*B[i][l]/v
    return r

def verify(x):
    def moment(f):
        return sum(q*f(m,h,h-2*j) for (m,h,j),q in x.items())
    assert x[13,3,0]==1 and min(x.values())>=0
    assert all(m+d in (0,4) or m==13 and d==3 for m,h,j in x for d in [h-2*j])
    funcs = (lambda m,h,d: 1, lambda m,h,d:m+d==0,
             lambda m,h,d:m,lambda m,h,d:m*m, lambda m,h,d:m*d,
             lambda m,h,d:d, lambda m,h,d:d*d, lambda m,h,d:h,
             lambda m,h,d:m*(m+d==0))
    assert [moment(f) for f in funcs]==[192,39,624,2496,0,0,192,192,39]
    ranks = []
    for k in range(14):
        weights = Counter()
        for (m,h,j),q in x.items():
            weights[h,j] += Q(q*K(k,m), val[h,j])
        H = [[sum(count*weights[t] for t,count in freq[i,j].items())
              for j in cells] for i in cells]
        ranks.append(psd_rank(H))
    print('Ranks on the ten orbit indicators for k=0,...,13:',ranks)
    print('Mass on edges with m != 1:',moment(lambda m,h,d: m+d==0 and m!=1))

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are active')
    rows = [triple(S,p) for S in combinations(range(9),3)
            for p in product([1,-1],repeat=3)]
    cells = {}
    for z in rows:
        cells.setdefault(relation(rows[0],z),[]).append(z)
    val = {i:len(xs) for i,xs in cells.items()}
    assert len(cells)==10 and len(rows)==672 and val[3,0]==1
    freq = {(i,j):Counter(relation(z,w) for z,w in product(xs,ys))
            for i,xs in cells.items() for j,ys in cells.items()}
    control = {(13,3,0):1,(1,1,1):36,(1,3,2):3,(1,3,0):3,
               (3,1,0):72,(4,0,0):32,(5,1,1):36,(5,3,2):9}
    verify(control)
    # Reconstructed from one floating basic solution of the distributed LP.
    numer = {(13,3,0):11,(0,2,1):24,(1,1,1):390,(1,3,0):20,
             (2,2,0):12,(2,2,2):6,(3,1,0):768,(3,3,1):27,
             (3,3,3):9,(4,0,0):368,(5,1,1):378,(5,3,2):93,(6,2,2):6}
    verify({t:Q(a,11) for t,a in numer.items()})
