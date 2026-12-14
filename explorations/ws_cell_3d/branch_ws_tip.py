"""Amplitude-parametrised Newton continuation of the axisymmetric WS-cell spike branch.
A = coefficient of J0(k1 r) in h (hexagon equivalent: A = 3*A_hex).  Unknowns: c_2..c_{N-1}, r."""
import numpy as np, json, sys, time
from ws_axi import *
chi=float(sys.argv[1]); Nr=int(sys.argv[2]); Nz=int(sys.argv[3]); Amax=float(sys.argv[4]); dA=float(sys.argv[5])
tag=sys.argv[6] if len(sys.argv)>6 else ''
c=WSCell(chi,Nr,Nz)
N=Nr
def h_of(a): return c.B@a
def resid(a,r):
    return a-c.P@c.T(h_of(a),r*c.Hc)
def mk(u,A):
    a=np.zeros(N); a[2:]=u; a[1]=A-u.sum(); return a
def solve(A,a,r,tol=1e-10,maxit=25):
    u=a[2:].copy()
    for it in range(maxit):
        a=mk(u,A)
        F=resid(a,r)
        if np.max(abs(F))<tol: return a,r,True,it
        J=np.zeros((N,N)); eps=1e-7
        for j in range(N-2):
            e=np.zeros(N-2); e[j]=eps; J[:,j]=(resid(mk(u+e,A),r)-F)/eps
        J[:,N-2]=(resid(a,r+eps)-F)/eps
        J[:,N-1]=0; J[0,N-1]=1   # row 0 (c0) is identically satisfied by shape -> pad
        d=np.linalg.lstsq(J,-F,rcond=None)[0]
        s=min(1.0,0.3/max(1e-14,np.max(abs(d[:N-1]))))
        u+=s*d[:N-2]; r+=s*d[N-2]
    return mk(u,A),r,False,maxit
def lam_max(a,r):
    h=h_of(a); eps=1e-7; Jm=np.zeros((N-1,N-1)); T0=c.P@c.T(h,r*c.Hc)
    for j in range(1,N):
        e=np.zeros(N); e[j]=eps; Jm[:,j-1]=((c.P@c.T(h_of(a+e),r*c.Hc))-T0)[1:]/eps
    ev=np.linalg.eigvals(Jm); return float(np.max(ev.real)), float(np.min(ev.real))
out=[]; a=np.zeros(N); r=1.0
As=np.arange(dA,Amax+1e-9,dA)
t0=time.time()
for i,A in enumerate(As):
    a,r,ok,it=solve(A,a.copy(),r)
    h=h_of(a); hp=c.Dr@h
    rec=dict(A=float(A),r=float(r),ok=bool(ok),h0=float(c.B[0]@a*0+np.polyval([0],0)),hmax=float(h.max()),hmin=float(h.min()),
             htip=float(a.sum()),slope=float(np.max(abs(hp))),a=a.tolist())
    if i%int(sys.argv[7] if len(sys.argv)>7 else 4)==0 or not ok:
        rec['lam_max'],rec['lam_min']=lam_max(a,r)
    out.append(rec)
    print(f"A={A:.3f} r={r:.6f} ok={ok} it={it} tip={rec['htip']:.3f} slope={rec['slope']:.2f} lam={rec.get('lam_max','')} t={time.time()-t0:.0f}s"); sys.stdout.flush()
    if not ok or rec['slope']>6: break
json.dump(dict(chi=chi,Nr=Nr,Nz=Nz,branch=out),open(f'ws_tip_chi{chi:g}{tag}.json','w'))
