import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
B,O,A,Y='#257de0','#f47230','#00b894','#f2a600'; TXT='#333333'; GR='#9c9c9c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':GR,
 'axes.labelcolor':TXT,'xtick.color':TXT,'ytick.color':TXT,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':2,'legend.frameon':False})
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
d=json.load(open('htheta.json')); th=np.array(d['theta'])
s2,s3,s6=np.sqrt(2),np.sqrt(3),np.sqrt(6)
def hcl(t,L):
    t=np.deg2rad(t); Kp,Km=np.sqrt(2+2*np.cos(t)),np.sqrt(2-2*np.cos(t))
    a=(Kp**3+Km**3)/4-9/8-np.cos(t)**2/4
    b=4-(Kp+Km)-(Kp**3+Km**3)/4-sum((K*(4-K))**2/(K-1)**2 for K in (Kp,Km))/8
    return a+b*L*L
tt=np.linspace(1,179,2000)
for (key,col,lab) in [('0.2000',B,'Λ=0.2 (χ=0.5)'),('0.3333',A,'Λ=1/3 (χ=1)'),('0.5000',O,'Λ=0.5 (χ=2)')]:
    L=float(key); hh=hcl(tt,L); hh[np.abs(tt-120)<0.6]=np.nan; hh[np.abs(tt-60)<0.6]=np.nan
    ax[0].plot(tt,hh,color=col,lw=1.6,label=lab)
    ax[0].plot(th[::8],np.array(d['res'][key]['h'])[::8],'o',color=col,ms=4,mfc='none')
    g=5/16-L*L; ax[0].axhline(g,color=col,lw=1,ls=':')
    ax[0].plot([120],[hcl(np.array([120.0]),L)[0] if False else (12*s3-15)/16+(2-37*s3)/16*L*L],'D',color=col,ms=7)
ax[0].set_ylim(-8,3); ax[0].set_xlim(0,180); ax[0].set_xticks([0,30,60,90,120,150,180])
ax[0].set_xlabel('angle θ between wave vectors [deg]'); ax[0].set_ylabel(r'cross coupling $h(\theta)$')
ax[0].text(3,2.4,'lines: closed form   ○: perturbation code   ◇: regular part at 120° (= g_h)\ndotted: self-coupling g = 5/16 − Λ²',fontsize=8.5,color=TXT,va='top')
ax[0].legend(loc='lower left',fontsize=9); ax[0].set_title('(a) cubic cross-coupling, deep layer',loc='left')
f=json.load(open('fold.json')); rows=f['rows']
chi=np.linspace(0.02,1.04,300); L=chi/(2+chi); gam=0.75*L; G3=((24*s3-25)-(12+74*s3)*L*L)/16
epsF=-gam**2/(4*G3); drl=(1-np.sqrt(1+np.maximum(epsF,-0.99)))*100
ax[1].semilogy(chi,drl,color=B,label='leading order: $\\varepsilon_F=-\\gamma^2/4(g+2h)$')
ax[1].semilogy([r['chi'] for r in rows],[r['dr_pct'] for r in rows],'o',color=O,ms=6,label='with γ(1+ε) factor')
ax[1].axvline(f['chiH'],color=TXT,lw=1); ax[1].text(f['chiH']-0.02,0.012,'χ_H ≈ 1.048\n(g+2h → 0)',ha='right',color=TXT,fontsize=9)
ax[1].axvspan(0.6,1.05,color='#f2f2f2',zorder=0); ax[1].text(0.62,40,'fold amplitude A_F > 0.15 l_c:\nweakly-nonlinear estimate\nonly qualitative',fontsize=8.5,color=TXT,va='top')
ax[1].set_xlabel('χ'); ax[1].set_ylabel(r'hysteresis width $1-M_F/M_c$  [%]'); ax[1].set_xlim(0,1.1)
ax[1].legend(loc='lower right',fontsize=9); ax[1].set_title('(b) hexagon fold (subcritical onset), deep layer',loc='left')
fig.tight_layout(); fig.savefig('fig4_hexagon_cubic.png',dpi=150)
