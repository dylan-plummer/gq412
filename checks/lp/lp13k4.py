"""2-point LP (product of H(13,4) and the signed-triple scheme on Z^9) for a root with neighbourhood 13K4 in an
arbitrary srg(245,52,3,13).  Types (m,h,j); adjacency forced by m+d in {0,4} off the diagonal."""
import numpy as np, itertools, sys
from math import comb
from scipy.optimize import linprog
rows=[]
for S in itertools.combinations(range(9),3):
    for s in itertools.product((1,-1),repeat=3):
        z=np.zeros(9,int); z[list(S)]=s; rows.append(z)
Zm=np.array(rows); T=np.abs(Zm)
Hm=T@T.T; Dm=Zm@Zm.T; Jm=(Hm-Dm)//2
classes=sorted({(int(h),int(j)) for h,j in zip(Hm.ravel(),Jm.ravel())})
print('triple classes',classes)
# eigen-decomposition of the triple scheme via a generic element of the Bose-Mesner algebra
rng=np.random.default_rng(0); coef={c:rng.normal() for c in classes}
Mgen=np.zeros(Hm.shape)
for c in classes: Mgen+= coef[c]*((Hm==c[0])&(Jm==c[1]))
w,V=np.linalg.eigh(Mgen)
groups=[];   # cluster eigenvalues
order=np.argsort(w); cur=[order[0]]
for a,b in zip(order,order[1:]):
    if abs(w[b]-w[a])<1e-6: cur.append(b)
    else: groups.append(cur); cur=[b]
groups.append(cur)
print('eigenspaces',len(groups),'dims',[len(g) for g in groups])
# zonal function of each eigenspace at class c: (E)_{0,y} * n / mult, averaged over y in class c
idx0=0
Qtri=[]
for g in groups:
    E=V[:,g]@V[:,g].T
    vals={}
    for c in classes:
        mask=(Hm[idx0]==c[0])&(Jm[idx0]==c[1])
        vals[c]=E[idx0,mask].mean()*672/len(g)   # normalized so value at identity class = 1
    Qtri.append((len(g),vals))
for dim,vals in Qtri: print(dim,{c:round(v,4) for c,v in vals.items()})
np.save('qtri.npy',np.array([[vals[c] for c in classes] for _,vals in Qtri]))
