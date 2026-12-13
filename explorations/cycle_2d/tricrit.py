import numpy as np, sys, json
out=[]
for chi in [1.0,1.5,2.0,2.5,2.75,3.0,3.5,4.0,5.0,6.0,8.0]:
    sys.argv=['x',str(chi),'64']
    exec(open('newton_branch.py').read().split("out=[]")[0])
    cs=[]
    a=np.zeros(K); r=1.0
    for A in [0.03,0.06]:
        a,r,ok,it=solve(A,a.copy(),r,tol=1e-13)
        cs.append((r-1)/A**2)
    c0=(4*cs[0]-cs[1])/3   # Richardson in A^2
    out.append((chi,c0)); print(chi,cs,c0); sys.stdout.flush()
json.dump(out,open('tricrit.json','w'))
