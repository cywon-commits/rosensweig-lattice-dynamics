import numpy as np
from lattice_pert import *
def ab(deg):
    hs=[]
    for Lam in [0.2,0.5]:
        mu=(1+Lam)/(1-Lam); _,g,h=coeffs(mu,np.deg2rad(deg)); hs.append(h)
    b=(hs[1]-hs[0])/(0.25-0.04); a=hs[0]-b*0.04; return a,b
degs=[d for d in np.arange(5,176,5) if d not in (60,120)]
A=[];B=[];X=[]
for d in degs:
    a,b=ab(d); th=np.deg2rad(d); Kp,Km=np.sqrt(2+2*np.cos(th)),np.sqrt(2-2*np.cos(th))
    a_guess=(Kp**3+Km**3)/4-9/8-np.cos(th)**2/4
    res=-sum((K*(4-K))**2/(K-1)**2 for K in (Kp,Km))/8
    A.append(a-a_guess); B.append(b-res); X.append((1,np.cos(th)**2,Kp+Km,Kp**3+Km**3,Kp**4+Km**4,np.cos(th)**4))
A=np.array(A);B=np.array(B);X=np.array(X)
print('a residual max:',np.max(abs(A)))
for cols in [[0,1],[0,1,2],[0,1,3],[0,1,2,3],[0,1,2,3,5]]:
    c,*_=np.linalg.lstsq(X[:,cols],B,rcond=None); print(cols,c.round(10),'maxres',np.max(abs(X[:,cols]@c-B)))
