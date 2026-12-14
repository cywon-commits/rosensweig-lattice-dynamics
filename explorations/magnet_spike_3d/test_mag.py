import numpy as np, time
from magnet_axi import MagnetDish
c=MagnetDish(2.0,R=20,d=3,Nr=64,Nz=14)
c.set_field(1.0,0.0,-10.0)
h=np.zeros(c.Nr); Hr,Hz,Hn=c.magnetics(h)
print('flat uniform: Hz fluid',Hz[:3],'expected',c.Ha0/c.mu, 'Hr max',abs(Hr).max())
t=time.time(); c.T(h); print('T time',time.time()-t)
# linear lambda vs k at r0=1 (finite depth d=3)
for n in [1,2,3,5,7,9]:
    e=1e-6*c.B[:,n]; Th=(c.T(e)-c.T(-e))/2; lam=(c.P@Th)[n]/1e-6
    k=c.k[n]; print(f'k={k:.3f} lambda={lam:.6f} deep-layer 2k/(1+k^2)={2*k/(1+k*k):.6f}')
# convergence with resolution for a flat surface in dipole field
for Nr,Nz in [(48,12),(64,14),(80,18)]:
    c=MagnetDish(2.0,R=20,d=3,Nr=Nr,Nz=Nz); c.set_field(0.9,0.2,-10.0)
    Hr,Hz,Hn=c.magnetics(np.zeros(Nr))
    from scipy.interpolate import interp1d
    f=interp1d(c.r,Hz,fill_value='extrapolate'); print(Nr,Nz,'Hz fluid at r=0.5,3,8:',f([0.5,3,8]))
