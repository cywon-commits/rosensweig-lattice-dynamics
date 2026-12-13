import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
B,O,A,Y,MG,G='#257de0','#f47230','#00b894','#f2a600','#ee7fac','#008a17'
TXT='#333333'; GR='#9c9c9c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':GR,'axes.labelcolor':TXT,'xtick.color':TXT,'ytick.color':TXT,
    'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':2,'legend.frameon':False})
# ---------------- Fig 1
d=json.load(open('rate.json'))
fig,ax=plt.subplots(1,3,figsize=(13.5,4))
r=np.array([e['r'] for e in d['normal']]); rate=np.array([e['rate'] for e in d['normal']])
xx=np.linspace(0,1,50); ax[0].plot(xx,xx,color=GR,lw=1.5,label=r'theory $\lambda_{\max}=(M/M_c)^2$')
ax[0].plot(r**2,rate,'o',color=B,ms=8,label='measured (BEM cycle, α=1)')
ax[0].set_xlabel(r'$(M/M_c)^2$'); ax[0].set_ylabel('contraction factor per cycle'); ax[0].legend(loc='upper left')
ax[0].set_title('(a) spectral radius of the cycle',loc='left')
n6=np.array([e['n6'] for e in d['normal']]); xs=1/(1-r**2)
ax[1].plot(xs,n6,'o',color=B,ms=8,label='cycles to reduce error 10⁻⁶')
xl=np.linspace(1,26,50); ax[1].plot(xl,np.log(1e6)*xl,color=GR,lw=1.5,label=r'$\ln(10^6)/(1-r^2)$')
ax[1].set_xlabel(r'$1/(1-(M/M_c)^2)$'); ax[1].set_ylabel('cycles'); ax[1].legend(loc='upper left')
ax[1].set_title('(b) critical slowing down',loc='left')
cols={(-0.7,1.0):(B,'λ=−0.7, α=1'),(-1.3,1.0):(O,'λ=−1.3, α=1'),(-1.3,0.6):(A,'λ=−1.3, α=0.6')}
for e in d['tang']:
    k=(e['lam'],e['alpha'])
    if k not in cols: continue
    c=np.array(e['cmode']); n=np.arange(1,len(c)+1)
    col,lab=cols[k]
    ax[2].semilogy(n,np.abs(c),'-',color=col,lw=1.5,label=lab)
    ax[2].semilogy(n[c>0],c[c>0],'^',color=col,ms=5); ax[2].semilogy(n[c<0],-c[c<0],'v',color=col,ms=5)
ax[2].set_ylim(1e-16,1); ax[2].set_xlim(0,45)
ax[2].set_xlabel('cycle n'); ax[2].set_ylabel(r'$|a_{q_c}|$  (▲ +, ▼ −)'); ax[2].legend(loc='lower left')
ax[2].set_title('(c) tangential field: stable surface, λ<−1',loc='left')
fig.tight_layout(); fig.savefig('fig1_convergence.png',dpi=150)
# ---------------- Fig 2
fig,ax=plt.subplots(2,2,figsize=(12,8.5))
for chi,col in [(2,B),(4,A),(6,O)]:
    br=json.load(open(f'newton_chi{chi}.json'))['branch']
    br=[b for b in br if b['slope']<2.9]
    rr=np.r_[[1.0],[b['r'] for b in br]]; pp=np.r_[[0],[b['ptp'] for b in br]]; st=np.r_[[True],[b['lam_even']<1 for b in br]]
    # split into contiguous stable / unstable runs (each drawn as one polyline)
    i=0
    while i<len(rr)-1:
        j=i+1
        while j<len(rr)-1 and st[j+1]==st[i+1]: j+=1
        ax[0,0].plot(rr[i:j+1],pp[i:j+1],ls='-' if st[i+1] else (0,(4,2.5)),color=col,lw=2 if st[i+1] else 1.6)
        i=j
    ax[0,0].plot([],[],'-',color=col,label=f'χ={chi}')
ax[0,0].plot([0.94,1.0],[0,0],'-',color=TXT,lw=2); ax[0,0].plot([1.0,1.25],[0,0],'--',color=TXT,lw=1.5)
h6=json.load(open('hyst_chi6.json'))
ax[0,0].plot([u[0] for u in h6['up']],[u[1] for u in h6['up']],'^',color=MG,ms=8,mfc='none',mew=1.6,label='Picard, field up (χ=6)')
ax[0,0].plot([u[0] for u in h6['down']],[u[1] for u in h6['down']],'v',color=MG,ms=8,label='Picard, field down (χ=6)')
ax[0,0].plot([],[],'--',color=GR,lw=1.5,label='unstable (λ_even>1)')
ax[0,0].set_xlim(0.95,1.25); ax[0,0].set_xlabel(r'$M/M_c$ (far-field)'); ax[0,0].set_ylabel(r'peak-to-trough height  [$l_c$]')
ax[0,0].legend(loc='center right',fontsize=9); ax[0,0].set_title('(a) spike branches (Newton, Fix(Z₂)) + Picard hysteresis',loc='left')
br=json.load(open('newton_chi6.json'))['branch']; br=[b for b in br if b['slope']<2.9]
ax[0,1].plot([b['r'] for b in br],[b['lam_even'] for b in br],'o-',color=O,ms=4,lw=1.5,label='largest λ, even sector')
ax[0,1].plot([b['r'] for b in br],[b['lam_odd1'] for b in br],'s-',color=GR,ms=3,lw=1,label='largest λ, odd sector (translation)')
ax[0,1].axhline(1,color=TXT,lw=1)
for b in br: pass
ax[0,1].annotate('fold: λ=1',xy=(0.96713,1.0),xytext=(0.9695,1.045),arrowprops=dict(arrowstyle='->',color=TXT),color=TXT)
ax[0,1].set_xlabel(r'$M/M_c$'); ax[0,1].set_ylabel('eigenvalue of cycle Jacobian $J_T$')
ax[0,1].legend(loc='lower right',fontsize=9); ax[0,1].set_title('(b) χ=6: stability along the branch',loc='left')
tc=json.load(open('tricrit.json')); chis=np.array([t[0] for t in tc]); cs=np.array([t[1] for t in tc])
cg=np.linspace(0.5,9,200); Lg=cg/(2+cg)
ax[1,0].plot(cg,5/32-Lg**2/2,color=GR,lw=1.5,label=r'$c=\frac{5}{32}-\frac{\Lambda^2}{2},\ \Lambda=\frac{\chi}{2+\chi}$')
ax[1,0].plot(chis,cs,'o',color=B,ms=7,label='numerical (Newton, A→0)')
xs=(10+8*np.sqrt(5))/11; ax[1,0].axhline(0,color=TXT,lw=1); ax[1,0].axvline(xs,color=GR,lw=1,ls=':')
ax[1,0].annotate(r'$\chi^*=\frac{10+8\sqrt{5}}{11}\approx2.535$',xy=(xs,0),xytext=(4.2,0.05),arrowprops=dict(arrowstyle='->',color=TXT),color=TXT)
ax[1,0].text(0.7,-0.13,'supercritical  ←   → subcritical',color=TXT)
ax[1,0].set_xlabel('χ'); ax[1,0].set_ylabel(r'$c$ in  $M/M_c-1=c\,A^2+O(A^4)$'); ax[1,0].legend(loc='upper right',fontsize=9)
ax[1,0].set_title('(c) Landau coefficient of 2D ridges',loc='left')
br=json.load(open('newton_chi2.json'))['branch']
x=np.arange(192)*2*np.pi/192
for target,col in [(1.005,'#9dc8f7'),(1.03,'#519ced'),(1.08,'#2370cd'),(1.2,'#0e3d7e')]:
    b=min(br,key=lambda b:abs(b['r']-target)); h=np.array(b['h'])
    ax[1,1].plot(np.r_[x-np.pi,np.pi],np.r_[np.roll(h,96),np.roll(h,96)[0]],color=col,label=f"M/Mc={b['r']:.3f}")
ax[1,1].set_aspect('equal'); ax[1,1].set_xlabel(r'$x/l_c$'); ax[1,1].set_ylabel(r'$h/l_c$')
ax[1,1].legend(loc='upper left',fontsize=9); ax[1,1].set_title(r'(d) $\chi=2$ ridge profiles (one wavelength $2\pi l_c$)',loc='left')
fig.tight_layout(); fig.savefig('fig2_branches.png',dpi=150)
# ---------------- Fig 3
fig=plt.figure(figsize=(13,6)); gs=fig.add_gridspec(2,2,height_ratios=[1,1.2],width_ratios=[2,1])
a0=fig.add_subplot(gs[0,0]); a1=fig.add_subplot(gs[1,0],sharex=a0); a2=fig.add_subplot(gs[:,1])
for f,col,lab in [('nonuni_0.9_0.12.json',A,'case 1: local M/Mc 0.78–1.02'),('nonuni_0.975_0.125.json',B,'case 2: local M/Mc 0.85–1.10')]:
    d=json.load(open(f)); x=np.array(d['x']); L=d['L']; xc=np.where(x>L/2,x-L,x); o=np.argsort(xc)
    a0.plot(xc[o],np.array(d['rloc'])[o],color=col,label=lab)
    a1.plot(xc[o],np.array(d['h'])[o],color=col,label=lab)
    hist=np.array(d['hist']); a2.semilogy(np.arange(1,len(hist)+1),hist[:,1],color=col,lw=1.2,label=lab)
a0.axhline(1,color=TXT,lw=1); a0.set_ylabel(r'local $M/M_c$ (flat)'); a0.legend(loc='upper right',fontsize=9)
a0.set_title(r'(a) non-uniform field $H_z\approx H_0+A\,e^{-kz}\cos kx$,  $\chi=2$,  period $6\lambda_c$',loc='left')
a1.set_xlabel(r'$x/l_c$'); a1.set_ylabel(r'$h/l_c$')
a2.set_xlabel('cycle n'); a2.set_ylabel(r'$\max|h_{n+1}-h_n|$'); a2.legend(loc='upper right',fontsize=9)
a2.set_title('(b) convergence',loc='left')
a2.annotate('pinning mode\nλ = 0.9993\n(Aitken-accelerated\nafter n≈7800)',xy=(6000,3e-5),xytext=(2500,1e-8),arrowprops=dict(arrowstyle='->',color=TXT),color=TXT,fontsize=9)
fig.tight_layout(); fig.savefig('fig3_nonuniform.png',dpi=150)
