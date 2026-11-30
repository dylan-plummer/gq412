exec(open('lp13k4b.py').read().split("import sys")[0])
eq(lambda t: adj(t) and t[0]!=1, 0)          # GQ: adjacent exterior points agree in exactly one position
for name,f in [('h==2',lambda t:t[1]==2),('h>=2',lambda t:t[1]>=2)]:
    for s in (1,-1):
        r=linprog(s*np.array([float(f(t)) for t in types]),A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*n,method='highs')
        print('GQ control',name,'min' if s==1 else 'max',round(s*r.fun,6) if r.status==0 else r.message)
