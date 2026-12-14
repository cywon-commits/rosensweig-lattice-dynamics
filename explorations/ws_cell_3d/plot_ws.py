import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import j0
from ws_axi import WSCell
B,O,A,Y,MG,G='#257de0','#f47230','#00b894','#f2a600','#ee7fac','#008a17'
TXT='#333333'; GR='#9c9c9c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':GR,'axes.labelcolor':TXT,
 'xtick.color':TXT,'ytick.color':TXT,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':2,'legend.frameon':False})
files=[(0.5,'ws_branch_chi0.5.json',B),(1.0,'ws_branch_chi1.json',A),(1.5,'ws_branch_chi1.5_.json',Y),(2.0,'ws_branch_chi2.json',O),(3.0,'ws_branch_chi3.json',MG),(4.0,'ws_tip_chi4_.json',G)]
fig,ax=plt.subplots(2,2,figsize=(12.5,9))
summary=[]
for chi,f,col in files:
    d=json.load(open(f))['branch']; r=np.array([b['r'] for b in d]); tip=np.array([b['htip'] for b in d])
    r=np.r_[1.0,r]; tip=np.r_[0,tip]
    i=np.argmin(r)
    ax[0,0].plot(r[:i+1],tip[:i+1],ls=(0,(4,2.5)),color=col,lw=1.6)
    ax[0,0].plot(r[i:],tip[i:],'-',color=col,label=f'χ={chi:g}')
    # fold (parabolic refine)
    sl=slice(max(i-1,0),i+2); p=np.polyfit(tip[sl],r[sl],2); tf=-p[1]/(2*p[0]); rF=np.polyval(p,tf)
    # tip on upper branch at r=1 (jump height)
    up_r,up_t=r[i:],tip[i:]
    t1=np.interp(1.0,up_r,up_t) if up_r.max()>=1 else np.nan
    summary.append((chi,rF,tf,t1))
ax[0,0].axhline(0,color=TXT,lw=1.2); ax[0,0].plot([0.84,1.0],[0,0],'-',color=TXT,lw=2.5)
ax[0,0].plot([],[],ls=(0,(4,2.5)),color=GR,label='unstable (λ>1)')
ax[0,0].set_xlim(0.84,1.06); ax[0,0].set_ylim(-0.1,4.2)
ax[0,0].set_xlabel(r'$M/M_c$ (far field)'); ax[0,0].set_ylabel(r'spike tip height $h(0)$  [$l_c$]')
ax[0,0].legend(loc='upper left',fontsize=9); ax[0,0].set_title('(a) axisymmetric WS cell: spike branches',loc='left')
S=np.array(summary)
s3=np.sqrt(3); chis=np.linspace(0.02,1.04,300); L=chis/(2+chis); G3=((24*s3-25)-(12+74*s3)*L*L)/16; eF=-(0.75*L)**2/(4*G3)
ax[0,1].semilogy(chis,(1-np.sqrt(1+np.maximum(eF,-0.99)))*100,color=GR,label='hexagon weakly nonlinear (cubic truncation)')
ax[0,1].axvline(1.048,color=GR,lw=1,ls=':'); ax[0,1].text(1.06,0.03,'χ_H',color=TXT)
extra=[(0.25,0.999003)]
xs=np.r_[[e[0] for e in extra],S[:,0]]; ys=np.r_[[100*(1-e[1]) for e in extra],100*(1-S[:,1])]
ax[0,1].semilogy(xs,ys,'o-',color=O,ms=7,lw=1.5,label='WS cell, fully nonlinear')
for x,y in zip(xs,ys): ax[0,1].annotate(f'{y:.2f}%' if y<1 else f'{y:.1f}%',(x,y),textcoords='offset points',xytext=(6,-12),fontsize=8.5,color=TXT)
ax[0,1].set_xlabel('χ'); ax[0,1].set_ylabel(r'hysteresis width $1-M_F/M_c$ [%]'); ax[0,1].set_xlim(0,4.3)
ax[0,1].legend(loc='lower right',fontsize=9); ax[0,1].set_title('(b) hysteresis: theory breaks down, numerics do not',loc='left')
# (c) profiles chi=3: fold and r=1 and last
d=json.load(open('ws_branch_chi3.json'))['branch']; c=WSCell(3.0,40,18)
rr=np.linspace(0,c.R,300); kk=c.k
def prof(a): return (np.array(a)[None,:]*j0(np.outer(rr,kk))).sum(1)
i=int(np.argmin([b['r'] for b in d]))
picks=[(d[max(i-6,0)],'#f9c9b0','lower (unstable)'),(d[i],'#f47230','fold'),(min(d[i:],key=lambda b:abs(b['r']-1.0)),'#c4501a','upper, M=M_c'),(d[-1],'#7a2e0e','upper')]
for b,col,lab in picks:
    p=prof(b['a']); ax[1,0].plot(np.r_[-rr[::-1],rr],np.r_[p[::-1],p],color=col,label=f"{lab}: M/Mc={b['r']:.3f}")
ax[1,0].set_aspect('equal'); ax[1,0].set_xlabel(r'$r/l_c$'); ax[1,0].set_ylabel(r'$h/l_c$')
ax[1,0].legend(loc='upper right',fontsize=8.5); ax[1,0].set_title('(c) χ=3 spike profiles in the WS cell (R = j₁,₁ l_c)',loc='left')
# (d) initial slope vs hexagon theory
tab=[(0.25,-0.01470),(0.5,-0.02648),(1.0,-0.04408),(1.5,-0.05600),(2.0,-0.06408),(3.0,-0.07378)]
x=np.array([t[0] for t in tab]); bws=np.array([t[1] for t in tab]); Lx=x/(2+x)
cg=np.linspace(0.05,4,200); Lg=cg/(2+cg)
ax[1,1].plot(cg,-Lg/8,color=GR,label=r'hexagon theory: $dM/dA_0=-\Lambda/8$')
ax[1,1].plot(x,bws,'o',color=B,ms=7,label='WS cell (fit of first points)')
ax[1,1].set_xlabel('χ'); ax[1,1].set_ylabel(r'initial slope $d(M/M_c)/d h(0)$'); ax[1,1].legend(loc='upper right',fontsize=9)
ax[1,1].set_title('(d) weakly nonlinear check (m=0 projection of hexagon)',loc='left')
fig.tight_layout(); fig.savefig('fig5_ws_cell.png',dpi=150)
for s in summary: print('chi=%.2f r_F=%.5f hyst=%.2f%% tip_F=%.3f tip_at_Mc(upper)=%.3f'%(s[0],s[1],100*(1-s[1]),s[2],s[3]))
