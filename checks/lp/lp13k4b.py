import numpy as np, itertools
from math import comb
from scipy.optimize import linprog
classes=[(0,0),(1,0),(1,1),(2,0),(2,1),(2,2),(3,0),(3,1),(3,2),(3,3)]
Q=np.load('qtri.npy')            # rows: eigenspaces in order dims [9,8,27,216,84,180,48,63,36,1]
dims=[9,8,27,216,84,180,48,63,36,1]
# qtri.npy comes from lp13k4.py, whose eigenspace order depends on a seeded random element; guard the order used below
# (rows 0, 1, 8 = linear, support-linear, signed quadratic) by recomputing each multiplicity from Q and the class sizes:
# m_l = 672 / sum_c k_c q_l(c)^2 (q_l normalized to 1 at the identity class (3,0)). The listed dims are distinct.
_Z=[]
for _S in itertools.combinations(range(9),3):
    for _s in itertools.product((1,-1),repeat=3):
        _z=np.zeros(9,int); _z[list(_S)]=_s; _Z.append(_z)
_Z=np.array(_Z); _h=(np.abs(_Z)@np.abs(_Z[0])); _j=(_h-_Z@_Z[0])//2
_k=[int(((_h==h)&(_j==j)).sum()) for (h,j) in classes]
assert Q.shape==(10,10) and np.allclose(Q[:,classes.index((3,0))],1), 'qtri.npy: unexpected shape or normalization'
_m=[672/sum(k*q*q for k,q in zip(_k,Q[l])) for l in range(10)]
assert np.allclose(_m,dims,atol=1e-6), f'eigenspace order of qtri.npy differs from the listed dims: {np.round(_m,3)}'
K=lambda k,i: sum((-1)**j*3**(k-j)*comb(i,j)*comb(13-i,k-j) for j in range(k+1))
types=[(13,3,0)]
for m in range(13):
    for (h,j) in classes:
        d=h-2*j
        if m+d in (0,4): types.append((m,h,j))
n=len(types); ci={c:i for i,c in enumerate(classes)}
adj=lambda t: t!=(13,3,0) and t[0]+t[1]-2*t[2]==0
print(n,'types')
Aeq=[];beq=[]
def eq(f,v): Aeq.append([f(t) for t in types]); beq.append(v)
eq(lambda t: t==(13,3,0),1); eq(lambda t:1,192); eq(lambda t: adj(t),39)
eq(lambda t: K(1,13-t[0]),0); eq(lambda t: K(2,13-t[0]),0)
for l in (0,1,8): eq(lambda t,l=l: Q[l][ci[(t[1],t[2])]],0)       # linear, support-linear, signed quadratic
eq(lambda t: K(1,13-t[0])*Q[0][ci[(t[1],t[2])]],0)                # W^T Z = 0
eq(lambda t: adj(t)*t[0],39)
Aub=[];bub=[]
for k in range(14):
    for l in range(10):
        Aub.append([-K(k,13-t[0])*Q[l][ci[(t[1],t[2])]] for t in types]); bub.append(0)
import sys
obj=sys.argv[1] if len(sys.argv)>1 else None
c=np.zeros(n)
res=linprog(c,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*n,method='highs')
print('feasible' if res.status==0 else res.message)
if res.status==0:
    for t,v in zip(types,res.x):
        if v>1e-7: print(t,'adj' if adj(t) else '', round(v,4))
    # range of the GQ-violating quantities
    for name,f in [('adjacent with m!=1',lambda t: adj(t) and t[0]!=1),('h==2',lambda t:t[1]==2),('m>=8 offdiag',lambda t: t!=(13,3,0) and t[0]>=8)]:
        for s in (1,-1):
            r=linprog(s*np.array([float(f(t)) for t in types]),A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*n,method='highs')
            print(name,'min' if s==1 else 'max',round(s*r.fun,4) if r.status==0 else r.message)
