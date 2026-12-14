import numpy as np, json, sys
from energy_ws import WSCellR
from scipy.special import jn_zeros
j11=jn_zeros(1,1)[0]
cases=[(0.5,'ws_branch_chi0.5.json',1.0),(1.0,'ws_branch_chi1.json',1.0),(2.0,'ws_branch_chi2.json',1.0),(2.0,'ws_branch_chi2.json',0.97),(3.0,'ws_branch_chi3.json',1.0)]
ks=[0.88,0.92,0.96,1.0,1.04,1.08,1.12]
out=[]
for chi,f,rt in cases:
    d=json.load(open(f))['branch']; i=int(np.argmin([b['r'] for b in d])); up=d[i:]
    b=min(up,key=lambda b:abs(b['r']-rt)); a0=np.array(b['a'])
    rows=[]
    for k in ks:
        c=WSCellR(chi,R=j11/k); H1=rt*c.Hc
        h=c.B@a0
        h,n,ok=c.iterate(h,H1,alpha=1.0,tol=1e-10,maxit=4000)
        fk=c.energy(h,H1); hh=c.mean(h**2)
        rows.append((k,fk,hh,ok,n,float((c.P@h).sum())))
        print(f'chi={chi} r={rt} k={k:.2f} f={fk:.6f} <h2>={hh:.4f} tip={rows[-1][5]:.3f} ok={ok} n={n}'); sys.stdout.flush()
    R=np.array([(x[0],x[1],x[2]) for x in rows])
    p=np.polyfit(R[:,0],R[:,1],4); dp=np.polyder(p); d2=np.polyder(dp)
    roots=[x.real for x in np.roots(dp) if abs(x.imag)<1e-9 and 0.85<x.real<1.15]
    ks_=min(roots,key=lambda x:np.polyval(p,x)); f2=np.polyval(d2,ks_)
    h2=np.interp(ks_,R[:,0],R[:,2])
    B=ks_**2*f2/4
    out.append(dict(chi=chi,r=rt,kstar=float(ks_),B=float(B),h2=float(h2),B_lead=float(h2/4),rows=[list(map(float,x[:3])) for x in rows]))
    print(f'==> chi={chi} r={rt}: k*={ks_:.4f}  B={B:.5f}  <h2>/4={h2/4:.5f}  ratio={B/(h2/4):.3f}'); sys.stdout.flush()
json.dump(out,open('bulk_ws.json','w'))
