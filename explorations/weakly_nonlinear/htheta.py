import numpy as np, json
from lattice_pert import *
s2,s3,s6=np.sqrt(2),np.sqrt(3),np.sqrt(6)
def gn_FE(e): return (s2-9/8)+e*e*(4-3*s2)-e*e*(9-4*s2)/(3-2*s2)
def gt_FE(e):
    return (0.75*s6-1-5/16)+e*e*(4-1.75*s6)+e*e*(18+s3-4*s2-4*s6)/8/(3-s6+s2-s3)-e*e*(18-s3+4*s2-4*s6)/8/(3-s6-s2+s3)
def gh_FE(e): return (12*s3-15)/16+(2-37*s3)/16*e*e
for Lam in [0.2,1/3,0.5]:
    mu=(1+Lam)/(1-Lam)
    out={}
    for deg in [30,60,90,120]:
        _,g,h=coeffs(mu,np.deg2rad(deg)); out[deg]=h
    print(f"Lam={Lam:.3f} g={g:.6f} | h30={out[30]:.8f} FE g_t={gt_FE(Lam):.8f} | h90={out[90]:.8f} FE g_n={gn_FE(Lam):.8f} | h60={out[60]:.8f} h120={out[120]:.8f} FE g_h={gh_FE(Lam):.8f}")
# h(theta) curves
th=np.linspace(2,178,177); res={}
for Lam in [0.0,0.2,1/3,0.5]:
    mu=(1+Lam)/(1-Lam) if Lam>0 else 1+1e-7
    hs=[]
    for d in th:
        if abs(d-60)<1e-9 or abs(d-120)<1e-9: hs.append(np.nan); continue
        _,g,h=coeffs(mu,np.deg2rad(d)); hs.append(h)
    res[f'{Lam:.4f}']=dict(g=g,h=hs)
json.dump(dict(theta=th.tolist(),res=res),open('htheta.json','w'))
