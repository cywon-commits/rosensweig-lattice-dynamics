"""Amplitude-parametrised Newton continuation in the even (reflection-symmetric)
sector Fix(Z2): h = sum_{k=1..K} a_k cos(kx), L = 2pi.  Fix a_1 = A, solve for
(a_2..a_K, r).  Stability: eigenvalues of the Picard map Jacobian J_T in the
even and odd sectors (odd sector contains the translation Goldstone mode)."""
import numpy as np, json, sys, time
from ferro2d import *
chi=float(sys.argv[1]); N=int(sys.argv[2]) if len(sys.argv)>2 else 96
mc=Mc(chi); L=2*np.pi; K=N//2-1
x=np.arange(N)*L/N
C=np.array([np.cos(k*x) for k in range(1,K+1)])     # K x N
Sn=np.array([np.sin(k*x) for k in range(1,K+1)])
def h_of(a): return a@C
def proj(f,B): return 2*np.mean(B*f[None,:],axis=1)
cache={}
def model(r):
    return Ferro2D(N,L,chi,uniform_normal(r*mc/chi,chi))
def resid(a,r):
    m=model(r); return a-proj(m.T(h_of(a)),C)
def solve(A,a,r,tol=1e-11,maxit=30):
    for it in range(maxit):
        a[0]=A
        F=resid(a,r)
        if np.max(abs(F))<tol: return a,r,True,it
        # Jacobian wrt (a_2..a_K, r)
        Jm=np.zeros((K,K)); eps=1e-7
        for j in range(1,K):
            e=np.zeros(K); e[j]=eps
            Jm[:,j-1]=(resid(a+e,r)-resid(a-e,r))/(2*eps)
        Jm[:,K-1]=(resid(a,r+eps)-resid(a,r-eps))/(2*eps)
        d=np.linalg.solve(Jm,-F)
        s=min(1.0,0.3/max(1e-12,np.max(abs(d))))  # damped Newton
        a[1:]+=s*d[:K-1]; r+=s*d[K-1]
    return a,r,False,maxit
def stability(a,r):
    m=model(r); h=h_of(a); eps=1e-7
    Je=np.zeros((K,K)); Jo=np.zeros((K,K))
    for j in range(K):
        Te_p=m.T(h+eps*C[j]); Te_m=m.T(h-eps*C[j])
        Je[:,j]=proj((Te_p-Te_m)/(2*eps),C)
        To_p=m.T(h+eps*Sn[j]); To_m=m.T(h-eps*Sn[j])
        Jo[:,j]=proj((To_p-To_m)/(2*eps),Sn)
    ev_e=np.linalg.eigvals(Je); ev_o=np.linalg.eigvals(Jo)
    return ev_e, ev_o
out=[]
a=np.zeros(K); r=1.0
Alist=list(np.concatenate([np.linspace(0.01,0.3,15),np.linspace(0.32,float(sys.argv[3]) if len(sys.argv)>3 else 1.6,40)]))
for A in Alist:
    t=time.time()
    a,r,ok,it=solve(A,a.copy(),r)
    h=h_of(a); slope=np.max(abs(dx(h,L)))
    if not ok or slope>5:
        print('stop',A,ok,slope); break
    ev_e,ev_o=stability(a,r)
    le=float(np.max(ev_e.real)); lo=float(np.sort(ev_o.real)[::-1][0]); lo2=float(np.sort(ev_o.real)[::-1][1])
    lmin=float(min(ev_e.real.min(),ev_o.real.min()))
    out.append(dict(A=float(A),r=float(r),ptp=float(np.ptp(h)),slope=float(slope),lam_even=le,lam_odd1=lo,lam_odd2=lo2,lam_min=lmin,h=h.tolist()))
    print(f"A={A:.3f} r={r:.5f} ptp={np.ptp(h):.3f} slope={slope:.2f} lam_even={le:.4f} lam_odd=({lo:.4f},{lo2:.4f}) lam_min={lmin:.3f} it={it} {time.time()-t:.1f}s"); sys.stdout.flush()
json.dump(dict(chi=chi,N=N,branch=out),open(f'newton_chi{chi:g}.json','w'))
