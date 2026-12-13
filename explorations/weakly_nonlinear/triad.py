import sympy as sp
mu,c,K,P,A=sp.symbols('mu c K P A')
chi=mu-1
H1=sp.sqrt(2*(mu+1)/mu)/(mu-1)          # critical fluid field (mu0=sigma=rho g=1)
M=chi*H1; al=M/(1+mu)
# second-order potential at k=p+q (h2 set to 0: annihilated at criticality / handled by L(K))
A2=(4*mu*al*(1+c)+2*K*al*(1-mu))*P/(K*(1+mu))
H2z=-K*A2+2*al*P
Q=chi*al**2*(1-c)*P+chi*H1*H2z+chi**2*al**2*P+chi**2*H1*H2z+2*chi**2*H1*al*c*P+chi**2*H1**2*c*P
Q=sp.simplify(Q)
Lam=sp.Symbol('Lambda')
def inL(e): return sp.factor(sp.simplify(e.subs(mu,(1+Lam)/(1-Lam))))
# 2D check: self-interaction p=q, c=1, K=2, P=(A/2)^2/2 ; L(2)=1+4-2*2=1 ; h22 = 2*Q
h22=2*Q.subs({c:1,K:2,P:A**2/8})
print('2D check h22 =',inL(h22),'  (expect Lambda*A^2)')
# 3D hexagon triad: c=-1/2, K=1, P=(A/2)^2 ; solvability -4 s (A/2) - Q = 0 ; beta=(r-1)/A = s/A
Qh=Q.subs({c:-sp.Rational(1,2),K:1,P:A**2/4})
beta=sp.simplify(-Qh/(2*A)/A)
print('hexagon beta(mu) =',sp.factor(sp.simplify(beta)))
print('hexagon beta(Lambda) =',inL(beta))
# general kernel for unit p,q at angle with |p+q|=K=sqrt(2+2c):
Qg=sp.simplify(Q.subs(K,sp.sqrt(2+2*c))/P)
print('Q/P general (Lambda) =',sp.simplify(inL(Qg)))
