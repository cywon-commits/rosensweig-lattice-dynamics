import numpy as np, json
from energy_ws import WSCellR
from scipy.special import j0
chi=2.0; c=WSCellR(chi)
d=json.load(open('ws_branch_chi2.json'))['branch']
b=d[25]; a=np.array(b['a']); h=c.B@a; H1=b['r']*c.Hc
print('state r=%.4f tip=%.3f'%(b['r'],a.sum()))
# 1) split: exact surface+gravity vs path-integral of curvature+gravity
fs,fg,fm=c.energy_split(h,H1)
fsg_path=sum(w*c.mean((c.curvature(t*h)+t*h)*h) for t,w in zip(__import__('energy_ws').GL_T,__import__('energy_ws').GL_W))
print('surface+gravity exact %.10f  path %.10f'%(fs+fg,fsg_path))
# 2) path independence: straight vs curved path through a different shape
w2=0.4*c.B[:,2]-0.2*c.B[:,3]
f1=c.energy(h,H1)
f2=c.energy(h,H1,path=lambda t:(t*h+t*(1-t)*w2, h+(1-2*t)*w2))
f3=c.energy(h,H1,path=lambda t:(t**2*h, 2*t*h))
print('f straight %.10f  curved %.10f  t^2 %.10f'%(f1,f2,f3))
# 3) stationarity at equilibrium: directional derivative ~ 0, and = <residual v> for non-equilibrium
v=c.B[:,1]*0.01+c.B[:,4]*0.005
for eps in [1e-3,1e-4]:
    print('eq: (f(h+ev)-f(h-ev))/2e =', (c.energy(h+eps*v,H1)-c.energy(h-eps*v,H1))/(2*eps))
hn=h*1.1
print('non-eq: FD', (c.energy(hn+1e-4*v,H1)-c.energy(hn-1e-4*v,H1))/2e-4, ' <res v>', c.mean(c.residual(hn,H1)*v))
