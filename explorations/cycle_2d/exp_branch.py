import numpy as np, json, sys, time
from ferro2d import *
chi=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
mc=Mc(chi); L=2*np.pi; N=96
def model(r): return Ferro2D(N,L,chi,uniform_normal(r*mc/chi,chi))
x=np.arange(N)*L/N
out=dict(chi=chi,up=[],down=[],shapes={})
# start on the spike branch
r=1.04; h=0.02*np.cos(x)
m=model(r); h,n,ok,_=m.iterate(h,alpha=1.0,tol=1e-10,maxit=3000,sym='even')
print('start',r,n,ok,np.ptp(h))
H=h.copy()
for r in np.arange(1.04,1.6,0.02):
    m=model(r); t=time.time()
    hn,n,ok,_=m.iterate(H.copy(),alpha=1.0,tol=1e-10,maxit=3000,sym='even',blowup=5)
    print('up',round(r,3),n,ok,np.ptp(hn),np.max(np.abs(dx(hn,L))),round(time.time()-t,1)); sys.stdout.flush()
    if not ok or np.max(np.abs(dx(hn,L)))>4: break
    H=hn; out['up'].append((r,float(np.ptp(H)),n)); out['shapes'][f'{r:.3f}']=H.tolist()
H=np.array(out['shapes'][f'{1.04:.3f}'])
for r in np.arange(1.03,0.6,-0.01):
    m=model(r)
    hn,n,ok,_=m.iterate(H.copy(),alpha=1.0,tol=1e-10,maxit=4000,sym='even')
    print('down',round(r,3),n,ok,np.ptp(hn)); sys.stdout.flush()
    out['down'].append((r,float(np.ptp(hn)),n,bool(ok)))
    if np.ptp(hn)<1e-6: break
    H=hn; out['shapes'][f'{r:.3f}']=H.tolist()
json.dump(out,open(f'branch_chi{chi:g}.json','w'))
