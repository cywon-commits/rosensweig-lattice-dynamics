import numpy as np, json, sys, time
from ferro2d import *
chi=float(sys.argv[1]); N=int(sys.argv[2])
mc=Mc(chi); L=2*np.pi; x=np.arange(N)*L/N
def model(r): return Ferro2D(N,L,chi,uniform_normal(r*mc/chi,chi))
rs_up=[0.95,0.97,0.98,0.99,0.995,1.005,1.01,1.02]
rs_dn=[1.01,1.0,0.99,0.98,0.975,0.97,0.968,0.9675,0.966,0.964,0.96]
h=1e-3*np.cos(x); out=dict(up=[],down=[])
t0=time.time()
for r in rs_up:
    if np.ptp(h)<1e-2: h=h+1e-3*np.cos(x)        # residual noise seed
    h,n,ok,_=model(r).iterate(h,alpha=1.0,tol=1e-9,maxit=4000,sym='even')
    out['up'].append((r,float(np.ptp(h)),n,ok)); print('up',r,np.ptp(h),n,ok,round(time.time()-t0)); sys.stdout.flush()
for r in rs_dn:
    h,n,ok,_=model(r).iterate(h,alpha=1.0,tol=1e-9,maxit=4000,sym='even')
    out['down'].append((r,float(np.ptp(h)),n,ok)); print('down',r,np.ptp(h),n,ok,round(time.time()-t0)); sys.stdout.flush()
json.dump(out,open(f'hyst_chi{chi:g}.json','w'))
