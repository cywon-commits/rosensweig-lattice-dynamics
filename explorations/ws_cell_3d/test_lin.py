import numpy as np, time
from ws_axi import *
for chi in [1.0,3.0]:
    c=WSCell(chi,Nr=40,Nz=18)
    print('cond B',np.linalg.cond(c.B))
    h0=np.zeros(c.Nr); P0=c.pressure(h0)
    print('flat P spread',np.ptp(P0))
    eps=1e-6
    for n in [1,2,3,5,8]:
        h=eps*c.B[:,n]
        t=time.time(); dP=(c.pressure(h)-c.pressure(-h))/2; dt=time.time()-t
        amp=(c.P@dP)[n]/eps
        print(chi,n,c.k[n],amp,2*c.k[n],'rel err',amp/(2*c.k[n])-1,'t',round(dt,3))
    # T response at k1: lambda should be 1
    h=1e-6*c.B[:,1]; Th=(c.T(h)-c.T(-h))/2; print('lambda k1',(c.P@Th)[1]/1e-6)
