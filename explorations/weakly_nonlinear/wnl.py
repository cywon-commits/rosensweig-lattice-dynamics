"""Weakly nonlinear (Stokes-type) expansion of the 2D ferrofluid ridge, deep layers.
Units sigma=rho g=mu0=1, q_c=1, period 2pi.  Fluid z<h (mu), vacuum z>h.
E = e^{ix}; functions are Laurent polynomials in E."""
import sympy as sp
eps,A,mu,H1c,s = sp.symbols('epsilon A mu H1c s',positive=True)
E,z = sp.symbols('E z')
ORD=3
def cosk(k): return (E**k+E**-k)/2
# shape: h = eps A cos x + eps^2 h22 cos2x + eps^3 h33 cos3x  (mean 0: volume; no cos x beyond O(eps): defines A)
h22,h33 = sp.symbols('h22 h33')
h = eps*A*cosk(1)+eps**2*h22*cosk(2)+eps**3*h33*cosk(3)
H1 = H1c*(1+eps**2*s)          # far-field fluid H; r = H1/H1c
H2 = mu*H1                      # far-field vacuum H (flux continuity, mu0=1)
# potentials: phi1 = -H1 z + sum_j eps^j [a_j0 + sum_k a_jk e^{kz} cos kx], phi2 similarly with e^{-kz}
a={}; b={}
for j in range(1,ORD+1):
    for k in range(0,j+1):
        a[j,k]=sp.Symbol(f'a{j}{k}'); b[j,k]=sp.Symbol(f'b{j}{k}')
def phi(side):
    if side==1:
        return -H1*z+sum(eps**j*a[j,k]*(sp.exp(k*z)*cosk(k) if k>0 else 1) for (j,k) in a)
    return -H2*z+sum(eps**j*b[j,k]*(sp.exp(-k*z)*cosk(k) if k>0 else 1) for (j,k) in b)
X=sp.Symbol('x')
# derivatives: d/dx acts on E as i E d/dE
def ddx(f): return sp.I*E*sp.diff(f,E)
p1,p2=phi(1),phi(2)
def at_surface(f):
    return sp.series(f.subs(z,h),eps,0,ORD+1).removeO()
def trunc(f): return sp.expand(sp.series(sp.expand(f),eps,0,ORD+1).removeO())
hp=ddx(h); hpp=ddx(hp)
# BC1: phi1=phi2 at z=h
bc1=trunc(at_surface(p1-p2))
# BC2: mu*(dz phi1 - h' dx phi1) = (dz phi2 - h' dx phi2)
dz1,dz2=sp.diff(p1,z),sp.diff(p2,z)
dx1,dx2=ddx(p1),ddx(p2)
bc2=trunc(at_surface(mu*(dz1-hp*dx1)-(dz2-hp*dx2)))
# fluid-side field at surface
Hx=-at_surface(dx1); Hz=-at_surface(dz1)
g=1+hp**2
Hn2=trunc((Hz-hp*Hx)**2*trunc(sp.series(1/g,eps,0,ORD+1).removeO()))
Hsq=trunc(Hx**2+Hz**2)
chi=mu-1
Pm=trunc(chi/2*Hsq+chi**2/2*Hn2)
kappa=trunc(-hpp*sp.series(g**sp.Rational(-3,2),eps,0,ORD+1).removeO())
C=sp.symbols('C0:4')
press=trunc(kappa+h-Pm-sum(eps**j*C[j] for j in range(4)))
def coeff(expr,j,k):
    # coefficient of eps^j, cos(kx)  (E^k and E^-k equal by evenness)
    e=sp.expand(expr.coeff(eps,j))
    e=sp.expand(e*E**10)
    c=sp.Poly(e,E).coeff_monomial(E**(10+k))
    return sp.simplify(c*(2 if k>0 else 1))
sol={}
# order 0: constant pressure
eq0=sp.solve([coeff(press,0,0)],[C[0]],dict=True)[0]; sol.update(eq0)
for j in range(1,ORD+1):
    unknowns=[a[j,k] for k in range(j+1)]+[b[j,k] for k in range(j+1)]+[C[j]]
    eqs=[]
    for k in range(0,j+1):
        eqs+= [coeff(bc1,j,k).subs(sol), coeff(bc2,j,k).subs(sol), coeff(press,j,k).subs(sol)]
    if j==1:
        # cos x pressure gives criticality H1c; fix potential gauge b10=0
        unknowns=[a[1,0],a[1,1],b[1,1],C[1]]; eqs=[e.subs(b[1,0],0) for e in eqs]; sol[b[1,0]]=0
        lin=sp.solve([eqs[0],eqs[1],eqs[3],eqs[4]],[a[1,0],a[1,1],b[1,1],C[1]],dict=True)[0]
        sol.update(lin)
        crit=sp.factor(sp.simplify(eqs[5].subs(sol)))
        print('O(eps) cos x pressure:',crit)
        Hc=sp.solve(sp.Eq(crit,0),H1c)
        print('H1c candidates:',Hc)
        continue
    if j==2:
        unknowns=[a[2,0],a[2,1],a[2,2],b[2,1],b[2,2],C[2],h22]; sol[b[2,0]]=0
    if j==3:
        unknowns=[a[3,0],a[3,1],a[3,2],a[3,3],b[3,1],b[3,2],b[3,3],C[3],h33,s]; sol[b[3,0]]=0
    eqs=[sp.together(sp.expand(e.subs(sol))) for e in eqs]
    eqs=[e for e in eqs if e!=0]
    r=sp.solve(eqs,unknowns,dict=True)
    print('order',j,'nsol',len(r))
    sol.update({k:sp.together(v) for k,v in r[0].items()})
    if j==2: print('h22 =',sp.factor(sol[h22].subs(H1c,sp.sqrt(2*(mu+1)/mu)/(mu-1))))
Hcv=sp.sqrt(2*(mu+1)/mu)/(mu-1)
cval=sp.factor(sp.simplify(sp.together(sol[s]/A**2).subs(H1c,Hcv)))
print('c(mu) =',cval)
Lam=sp.Symbol('Lambda')
print('c(Lambda) =',sp.simplify(cval.subs(mu,(1+Lam)/(1-Lam))))

