import numpy as np, mpmath as mp
from lattice_pert import *
th=2*np.pi/3
rows=[]
for Lam in np.linspace(0.05,0.9,18):
    mu=(1+Lam)/(1-Lam)
    _,g,h=coeffs(mu,th)
    S=Solver(mu,th); F=S.solve(cos_modes({(1,0):1.0,(0,1):1.0,(-1,-1):1.0}))
    gam=-F[2][(1,0)].real
    # gamma(eps): r = H1scale
    gs=[]
    for r in [0.99,1.01]:
        S=Solver(mu,th,r); F=S.solve(cos_modes({(1,0):1.0,(0,1):1.0,(-1,-1):1.0})); gs.append(-F[2][(1,0)].real)
    deps=(1.01**2-0.99**2); dgam=(gs[1]-gs[0])/deps
    rows.append((Lam,g,h,gam,dgam/gam))
rows=np.array(rows)
L2=rows[:,0]**2
for name,col in [('g',1),('h120',2)]:
    X=np.c_[np.ones_like(L2),L2,L2**2]; c,res,*_=np.linalg.lstsq(X,rows[:,col],rcond=None)
    print(name,'fit 1,L^2,L^4:',c, 'maxres',np.max(abs(X@c-rows[:,col])))
print('gamma/Lambda:',(rows[:,3]/rows[:,0]).min(),(rows[:,3]/rows[:,0]).max())
print('dgamma/deps / gamma:',rows[:,4].min(),rows[:,4].max())
X=np.c_[np.ones_like(L2),L2]; c,*_=np.linalg.lstsq(X,rows[:,2],rcond=None)
mp.mp.dps=15
for v in c:
    print(v, mp.identify(v,['sqrt(3)']), mp.identify(v))
np.save('rows.npy',rows)
