import numpy as np, json, time
from ferro2d import *
chi=2.0; mc=Mc(chi)
L=2*np.pi*4; N=128
rng=np.random.default_rng(0)
x=np.arange(N)*L/N
h0=np.zeros(N)
for mode in range(1,13):
    h0+=rng.normal()*np.cos(2*np.pi*mode*x/L+rng.uniform(0,2*np.pi))
h0-=h0.mean(); h0*=1e-4/np.max(abs(h0))
res=[]
for r in [0.3,0.5,0.7,0.8,0.9,0.95,0.98]:
    M=r*mc; m=Ferro2D(N,L,chi,uniform_normal(M/chi,chi))
    t=time.time()
    h,n,ok,hist=m.iterate(h0.copy(),alpha=1.0,tol=1e-14,maxit=4000,record=True)
    amps=np.array([a for a,_,_ in hist])
    sel=np.where((amps<1e-6)&(amps>1e-11))[0]
    if len(sel)<3: sel=np.where(amps>1e-12)[0][-4:]
    rate=float(np.exp(np.polyfit(sel,np.log(amps[sel]),1)[0]))
    # iterations to reduce amplitude by 1e-6
    n6=np.argmax(amps<1e-10)+1
    res.append(dict(r=r,pred=r**2,rate=rate,n6=int(n6),pred_n6=float(np.log(1e-6)/np.log(r**2))))
    print(r, r**2, rate, n6, np.log(1e-6)/np.log(r**2), time.time()-t)
# tangential
out_t=[]
for lam in [-0.7,-1.3]:
    H0=np.sqrt(-lam*2*(2+chi)/chi**2)   # lam_min = -chi^2 H0^2/(2(2+chi))
    m=Ferro2D(N,L,chi,uniform_tangential(H0))
    for alpha in [1.0,0.6]:
        h,n,ok,hist=m.iterate(h0.copy(),alpha=alpha,tol=1e-14,maxit=60,record='full',blowup=1.0)
        c=[np.mean(hh*np.cos(x))*2 for _,_,hh in hist]   # q_c=1 mode (mode 4)
        out_t.append(dict(lam=lam,alpha=alpha,amp=[float(a) for a,_,_ in hist],cmode=[float(v) for v in c]))
        print('tang',lam,alpha,n,ok,[f"{v:.2e}" for v in c[:6]], hist[-1][0])
json.dump(dict(normal=res,tang=out_t),open('rate.json','w'))
