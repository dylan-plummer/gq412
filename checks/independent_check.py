"""Independent audit of the GQ(4,12) certificate (D.P./Claude, 29 Nov 2026). Exact arithmetic, stdlib only."""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb
# ---- 1. types: (m,h,j), d = h-2j, adjacency a
types=[(13,3,0,0)]  # (m,h,j,a) diagonal
for h in range(4):
    for j in range(h+1):
        d=h-2*j; m=4-d
        types.append((m,h,j,0))
types += [(1,1,1,1),(1,3,2,1)]
types=[t for t in types]
print('types',len(types),sorted(types))
# remove the nonadjacent (1,3,0)? keep: m+d=4 with d=3 gives m=1 -> listed in paper. check list
paper={(1,1,1),(1,3,0),(1,3,2),(2,2,0),(3,1,0),(3,3,1),(4,0,0),(4,2,1),(5,1,1),(5,3,2),(6,2,2),(7,3,3)}
assert {(m,h,j) for m,h,j,a in types if (m,h,j)!=(13,3,0)}==paper
P=lambda m:4*m-13
Q=lambda m:9*comb(m,2)-3*m*(13-m)+comb(13-m,2)
def F(m,h,j):
    d=h-2*j
    return [Fr(comb(h,2))-Fr(1,4)-Fr(4,7)*(h-1),
            Fr(d*d-h,2)*(h-2-Fr(1,7)),
            P(m)*(h-1),
            P(m)*d*(h-1-Fr(1,2)),
            Q(m)*d]
y=(-7292,-63,-4611,976,1200,98676); b=(2352,2688,336,336,14)
for m,h,j,a in types:
    d=h-2*j; delta=int((m,h,j)==(13,3,0))
    U=(a,m,d,m*d,h,delta)
    lhs=sum(yi*ui for yi,ui in zip(y,U))-sum(bi*fi for bi,fi in zip(b,F(m,h,j)))-336*(h>=2)
    rhs=1344*((m,h,j) in {(3,3,1),(7,3,3)})
    assert lhs==rhs,(m,h,j,a,lhs,rhs)
mom=(39,624,0,0,192,1)
print('identity holds on all 13 types; y.<U> =',sum(a*b_ for a,b_ in zip(y,mom)))
# ---- 2. kernels on all pairs of signed triples
rows=[]
for S in combinations(range(9),3):
    for s in product((1,-1),repeat=3):
        z=[0]*9
        for i,si in zip(S,s): z[i]=si
        rows.append(z)
assert len(rows)==672
def feats(z):
    t=[abs(x) for x in z]
    f1=[t[i]*t[k]-Fr(1,12)-Fr(2,7)*(t[i]+t[k]-Fr(2,3)) for i,k in combinations(range(9),2)]
    f2=[z[i]*z[k]*(t[bb]-Fr(1,7)) for i,k in combinations(range(9),2) for bb in range(9) if bb not in (i,k)]
    f3=[t[i]-Fr(1,3) for i in range(9)]
    f4=[z[i]*(t[bb]-Fr(1,4)) for i in range(9) for bb in range(9) if bb!=i]
    return f1,f2,f3,f4
FT=[feats(z) for z in rows]
dot=lambda u,v:sum(a*b_ for a,b_ in zip(u,v))
z0=0
for w in range(672):
    zz,ww=rows[z0],rows[w]
    h=sum(1 for i in range(9) if zz[i] and ww[i]); d=dot(zz,ww); j=(h-d)//2
    g=[dot(FT[z0][k],FT[w][k]) for k in range(4)]
    assert g[0]==Fr(comb(h,2))-Fr(1,4)-Fr(4,7)*(h-1)
    assert g[1]==Fr(d*d-h,2)*(h-2-Fr(1,7))
    assert g[2]==h-1
    assert g[3]==d*(h-1-Fr(1,2))
print('kernel features: formulas exact against a fixed triple (signed coordinate perms act transitively)')
# also a few random non-fixed pairs
import random; random.seed(1)
for _ in range(3000):
    a_,b2=random.randrange(672),random.randrange(672); zz,ww=rows[a_],rows[b2]
    h=sum(1 for i in range(9) if zz[i] and ww[i]); d=dot(zz,ww)
    assert dot(FT[a_][0],FT[b2][0])==Fr(comb(h,2))-Fr(1,4)-Fr(4,7)*(h-1)
    assert dot(FT[a_][1],FT[b2][1])==Fr(d*d-h,2)*(h-2-Fr(1,7))
    assert dot(FT[a_][3],FT[b2][3])==d*(h-1-Fr(1,2))
# P and Q as kernels on words: P = sum_p (4[=]-1), Q = sum_{p<q} products
for mm in range(14):
    v=[3]*mm+[-1]*(13-mm)
    assert sum(v)==P(mm) and sum(v[p]*v[q] for p,q in combinations(range(13),2))==Q(mm)
print('P, Q match the simplex-kernel sums for all m')
# ---- 3. STS(9) = AG(2,3) has no Pasch
pts=[(x,yy) for x in range(3) for yy in range(3)]
lines=set()
for p1,p2 in combinations(pts,2):
    p3=((-p1[0]-p2[0])%3,(-p1[1]-p2[1])%3); lines.add(frozenset((p1,p2,p3)))
assert len(lines)==12
pasch=0
for L4 in combinations(lines,4):
    U_=set().union(*L4)
    if len(U_)==6 and all(sum(p in L for L in L4)==2 for p in U_): pasch+=1
print('Pasch configurations in AG(2,3):',pasch)
# ---- 4. sign patterns on a fixed support: adjacent same-support rows must have d=-1
s3=list(product((1,-1),repeat=3))
print('d values vs z=(1,1,1):',sorted(set(sum(a*b_ for a,b_ in zip((1,1,1),s)) for s in s3)))
