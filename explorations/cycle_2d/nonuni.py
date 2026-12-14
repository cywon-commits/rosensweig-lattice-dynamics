import numpy as np, json, sys, time
from ferro2d import *
chi=2.0; mc=Mc(chi)
nlam=6; L=2*np.pi*nlam; N=96*nlam
k=2*np.pi/L
r0=float(sys.argv[1]) if len(sys.argv)>1 else 0.975; dr=float(sys.argv[2]) if len(sys.argv)>2 else 0.125
# flat-surface fluid field for normal Ha: Hfl = Ha*2/(2+chi);  M = chi*Hfl ; r = M/Mc
fac=chi*2/(2+chi)/mc
H0=r0/fac; A=dr/fac
def Ha(x,z):
    e=np.exp(-k*z)
    return A*e*np.sin(k*x), H0+A*e*np.cos(k*x)
m=Ferro2D(N,L,chi,Ha)
x=m.x
rng=np.random.default_rng(1)
h=1e-3*rng.normal(size=N); h=nyq_free(h-h.mean())
t=time.time()
h,n,ok,hist=m.iterate(h,alpha=1.0,tol=1e-9,maxit=3000,record=True,blowup=8)
print('converged',ok,n,np.ptp(h),time.time()-t)
# local criterion on the final surface: fluid-side normal field -> local M
Hn,Ht,q=m.magnetics(h)
# local flat estimate
rloc=fac*(H0+A*np.exp(-k*0)*np.cos(k*x))
json.dump(dict(x=x.tolist(),h=h.tolist(),rloc=rloc.tolist(),hist=[(a,d) for a,d,_ in hist],
               r0=r0,dr=dr,L=L,ok=ok,n=n),open(f'nonuni_{r0}_{dr}.json','w'))
