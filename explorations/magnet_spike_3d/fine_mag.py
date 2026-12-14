import numpy as np, json, sys, time
from magnet_axi import MagnetDish
from scipy.special import j0
r0=float(sys.argv[1]); lo=float(sys.argv[2]); hi=float(sys.argv[3]); st=float(sys.argv[4])
d=json.load(open(f'magramp_r{r0}.json')); k=np.array(d['k'])
c=MagnetDish(2.0,R=20,d=3,Nr=96,Nz=14)
def load(lst,dl):
    u=min(lst,key=lambda x:abs(x['delta']-dl)); a=np.array(u['a']); return c.B@a[:c.Nr] if len(a)==c.Nr else (a[None,:]*j0(np.outer(c.r,k))).sum(1)
ds=np.round(np.arange(lo,hi+1e-9,st),4)
out=dict(r0=r0,up=[],down=[]); t0=time.time()
h=load(d['up'],lo)
for dl in ds:
    c.set_field(r0,dl,-8.0); h,n,ok,_=c.iterate(h,alpha=0.8,tol=1e-7,maxit=3000)
    out['up'].append(dict(delta=float(dl),tip=float((c.P@h).sum()),n=n,ok=ok)); print('up',dl,out['up'][-1]['tip'],n,ok,round(time.time()-t0)); sys.stdout.flush()
h=load(d['down'],hi)
for dl in ds[::-1]:
    c.set_field(r0,dl,-8.0); h,n,ok,_=c.iterate(h,alpha=0.8,tol=1e-7,maxit=3000)
    out['down'].append(dict(delta=float(dl),tip=float((c.P@h).sum()),n=n,ok=ok)); print('dn',dl,out['down'][-1]['tip'],n,ok,round(time.time()-t0)); sys.stdout.flush()
json.dump(out,open(f'magfine_r{r0}.json','w'))
