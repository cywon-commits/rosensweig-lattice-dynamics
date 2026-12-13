import numpy as np, json, sys, time
from magnet_axi import MagnetDish
from scipy.special import j0
d=json.load(open('magramp_r0.8.json'))
st=[u for u in d['up'] if abs(u['delta']-0.42)<1e-9][0]
a=np.array(st['a']); k=np.array(d['k'])
for Nr,alpha in [(64,1.0),(64,0.6),(96,1.0)]:
    c=MagnetDish(2.0,R=20,d=3,Nr=Nr,Nz=14); c.set_field(0.8,0.44,-8.0)
    h=(a[None,:]*j0(np.outer(c.r,k))).sum(1)
    t=time.time(); h2,n,ok,hist=c.iterate(h,alpha=alpha,tol=1e-7,maxit=400)
    hist=np.array(hist); rat=hist[-1]/hist[-21] if len(hist)>21 else np.nan
    print(f'Nr={Nr} alpha={alpha} iters={n} ok={ok} last dh={hist[-1]:.2e} ratio20={rat:.3f} tip={(c.P@h2).sum():.4f} t={time.time()-t:.0f}s'); sys.stdout.flush()
