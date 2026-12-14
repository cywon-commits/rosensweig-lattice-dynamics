import numpy as np, json
from scipy.optimize import minimize_scalar
s3=np.sqrt(3)
D0=24*s3-25; D2=12+74*s3
LH=np.sqrt(D0/D2); chiH=2*LH/(1-LH)
print('Lambda_H',LH,'chi_H',chiH, 'D0/16',D0/16,'D2/16',D2/16)
def coefs(chi):
    L=chi/(2+chi); gam=0.75*L; G3=(D0-D2*L*L)/16; return L,gam,G3
rows=[]
for chi in [0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.03]:
    L,gam,G3=coefs(chi)
    epsF=-gam**2/(4*G3); AF=gam/(2*G3)
    # with gamma(1+eps): eps(A) = (-gam A + G3 A^2)/(1+gam A)
    f=lambda A: (-gam*A+G3*A*A)/(1+gam*A)
    r=minimize_scalar(f,bounds=(0,50*AF+1),method='bounded',options={'xatol':1e-12})
    epsF2,AF2=r.fun,r.x
    rF=np.sqrt(1+epsF2)
    rows.append(dict(chi=chi,Lam=L,gamma=gam,G3=G3,epsF=epsF,AF=AF,epsF_corr=epsF2,AF_corr=AF2,dr_pct=(1-rF)*100))
    print(f"chi={chi:4.2f} Lam={L:.4f} G3={G3:.4f} epsF={epsF:.5f} AF={AF:.4f} | (1+eps)-corrected epsF={epsF2:.5f} AF={AF2:.4f} | hysteresis 1-r_F={100*(1-rF):.3f}%  peak-trough at fold={4.5*AF2:.3f} l_c")
json.dump(dict(rows=rows,chiH=chiH),open('fold.json','w'))
