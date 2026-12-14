import numpy as np, json, sys
from energy_ws import WSCellR
files=[(0.5,'ws_branch_chi0.5.json'),(1.0,'ws_branch_chi1.json'),(1.5,'ws_branch_chi1.5_.json'),(2.0,'ws_branch_chi2.json'),(3.0,'ws_branch_chi3.json'),(4.0,'ws_tip_chi4_.json')]
out={}
for chi,f in files:
    c=WSCellR(chi); d=json.load(open(f))['branch']
    i=int(np.argmin([b['r'] for b in d]))
    rows=[]
    for b in d:
        a=np.array(b['a']); h=c.B@a
        rows.append((b['r'],float(a.sum()),c.energy(h,b['r']*c.Hc)))
    R=np.array(rows)
    up=R[i:]                       # upper (stable) branch
    j=np.where(np.diff(np.sign(up[:,2]))!=0)[0]
    rM=np.nan
    if len(j):
        j=j[0]; rM=np.interp(0,[up[j,2],up[j+1,2]],[up[j,0],up[j+1,0]])
    rF=R[i,0]
    out[chi]=dict(rows=R.tolist(),i_fold=i,rM=float(rM),rF=float(rF))
    print(f'chi={chi}: r_F={rF:.5f}  r_M={rM:.5f}  (1-r_M)/(1-r_F)={(1-rM)/(1-rF):.3f}   f at fold={R[i,2]:.5f}'); sys.stdout.flush()
json.dump(out,open('maxwell_ws.json','w'))
