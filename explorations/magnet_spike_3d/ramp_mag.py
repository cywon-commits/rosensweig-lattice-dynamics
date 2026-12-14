import numpy as np, json, sys, time
from magnet_axi import MagnetDish
r0=float(sys.argv[1]); dmax=float(sys.argv[2]); step=float(sys.argv[3]); chi=float(sys.argv[4]) if len(sys.argv)>4 else 2.0
zm=-8.0
c=MagnetDish(chi,R=20,d=3,Nr=96,Nz=14)
h=np.zeros(c.Nr); out=dict(r0=r0,chi=chi,zm=zm,R=20,d=3,r=c.r.tolist(),k=c.k.tolist(),up=[],down=[])
def rec(lst,delta,h,n,ok):
    a=c.P@h; tip=float(a.sum())
    # local maxima beyond centre (ring crests)
    rr=np.linspace(0,c.R,800); from scipy.special import j0
    prof=(a[None,:]*j0(np.outer(rr,c.k))).sum(1)
    mx=[float(rr[i]) for i in range(1,len(rr)-1) if prof[i]>prof[i-1] and prof[i]>prof[i+1] and prof[i]-prof.min()>0.05]
    lst.append(dict(delta=float(delta),tip=tip,n=n,ok=bool(ok),a=a.tolist(),crests=mx))
    print(f'{"up" if lst is out["up"] else "dn"} delta={delta:.3f} tip={tip:.4f} iters={n} ok={ok} crests={np.round(mx,2).tolist()} t={time.time()-t0:.0f}s'); sys.stdout.flush()
t0=time.time()
ds=np.round(np.arange(0,dmax+1e-9,step),4)
for dl in ds:
    c.set_field(r0,dl,zm); hprev=h.copy(); h,n,ok,_=c.iterate(h,alpha=0.8,tol=1e-7,maxit=1500)
    if not ok and (not np.all(np.isfinite(h)) or np.max(abs(h))>11):
        print('blow-up at',dl); h=hprev; ds=ds[ds<dl]; break
    rec(out['up'],dl,h,n,ok)
    json.dump(out,open(f'magramp_r{r0}.json','w'))
for dl in ds[::-1][1:]:
    c.set_field(r0,dl,zm); h,n,ok,_=c.iterate(h,alpha=0.8,tol=1e-7,maxit=1500)
    rec(out['down'],dl,h,n,ok)
    json.dump(out,open(f'magramp_r{r0}.json','w'))
