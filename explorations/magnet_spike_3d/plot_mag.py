import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import j0
from magnet_axi import MagnetDish
B,O,A,Y,MG='#257de0','#f47230','#00b894','#f2a600','#ee7fac'; TXT='#333333'; GR='#9c9c9c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':GR,'axes.labelcolor':TXT,
 'xtick.color':TXT,'ytick.color':TXT,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':2,'legend.frameon':False})
fig=plt.figure(figsize=(13,9)); gs=fig.add_gridspec(2,2,height_ratios=[1,1])
a0=fig.add_subplot(gs[0,0]); a1=fig.add_subplot(gs[0,1]); a2=fig.add_subplot(gs[1,0]); a3=fig.add_subplot(gs[1,1])
summ={}
for f,col in [('magramp_r0.8.json',B),('magramp_r0.9.json',O)]:
    d=json.load(open(f)); r0=d['r0']
    up=[(u['delta'],u['tip'],u['n']) for u in d['up'] if u['ok']]; dn=[(u['delta'],u['tip'],u['n']) for u in d['down'] if u['ok']]
    U=np.array(up); D=np.array(dn)
    a0.plot(r0+U[:,0],U[:,1],'^-',color=col,ms=5,lw=1.2,label=f'bias M₀/M_c={r0}: field up')
    if len(D): a0.plot(r0+D[:,0],D[:,1],'v--',color=col,ms=5,lw=1.2,mfc='white',label=f'bias {r0}: field down')
    F=json.load(open(f'magfine_r{r0}.json'))
    fu=np.array([(x['delta'],x['tip']) for x in F['up']]); fd=np.array([(x['delta'],x['tip']) for x in F['down']])
    a2.plot(r0+fu[:,0],fu[:,1],'^-',color=col,ms=6,lw=1.2,label=f'bias {r0}: up')
    a2.plot(r0+fd[:,0],fd[:,1],'v--',color=col,ms=6,lw=1.2,mfc='white',label=f'bias {r0}: down')
    # jumps
    iu=np.argmax(np.diff(U[:,1])); jd=np.argmax(-np.diff(D[::-1,1])) if len(D) else None
    summ[r0]=dict(up_jump=(U[iu,0],U[iu+1,0]),tip_after_up=U[iu+1,1])
    if len(D):
        Dd=D[::-1]; jd=np.argmax(np.abs(np.diff(Dd[:,1]))); summ[r0]['down_drop']=(Dd[jd,0],Dd[jd+1,0]); summ[r0]['tip_before_drop']=Dd[jd+1,1]
a0.axvline(1.0,color=TXT,lw=1); a0.axvline(0.9418,color=GR,lw=1,ls=':'); a0.text(0.9418,1.6,' lattice fold\n r_F(χ=2)=0.942',fontsize=8.5,color=TXT,va='top')
a0.set_xlabel('on-axis local drive  (M₀+ΔM_axis)/M_c  [flat-layer estimate]'); a0.set_ylabel(r'spike tip height $h(0)$ [$l_c$]')
a0.legend(loc='upper left',fontsize=8.5); a0.set_title('(a) single spike above a magnet: hysteresis (χ=2)',loc='left')
a2.set_xlabel('on-axis local drive (M₀+ΔM_axis)/M_c'); a2.set_ylabel(r'spike tip height $h(0)$ [$l_c$]'); a2.legend(loc='upper left',fontsize=8.5)
a2.set_title('(c) jumps resolved (step 0.005): hysteresis shrinks with lower bias',loc='left')
# profiles for r0=0.9 at a few deltas (up branch)
d=json.load(open('magramp_r0.9.json')); k=np.array(d['k']); rr=np.linspace(0,12,500)
c=MagnetDish(2.0,R=20,d=3,Nr=96,Nz=14)
sel=[0.06,0.08,0.10,0.20,0.40]; cols=['#b6d5f8','#6aabf1','#257de0','#1757ac','#0e3d7e']
for dl,cl in zip(sel,cols):
    u=[x for x in d['up'] if abs(x['delta']-dl)<1e-9]
    if not u: continue
    a=np.array(u[0]['a']); p=(a[None,:]*j0(np.outer(rr,k))).sum(1)
    a1.plot(np.r_[-rr[::-1],rr],np.r_[p[::-1],p],color=cl,lw=1.8,label=f'axis drive {0.9+dl:.2f}')
a1.set_aspect('equal'); a1.set_xlabel(r'$r/l_c$'); a1.set_ylabel(r'$h/l_c$'); a1.legend(loc='upper right',fontsize=8.5)
a1.set_title('(b) profiles, bias 0.9 (field up)',loc='left')
for dl,cl in zip(sel,cols):
    c.set_field(0.9,dl,-8.0); rl=c.Ha(rr,0*rr)[1]/c.Ha0c
    a3.plot(rr,rl,color=cl,lw=1.6,label=f'δ={dl:.2f}')
a3.axhline(1,color=TXT,lw=1); a3.axhline(0.9418,color=GR,lw=1,ls=':')
a3.set_xlabel(r'$r/l_c$'); a3.set_ylabel('local drive of the applied field (flat layer)'); a3.legend(loc='upper right',fontsize=8.5)
a3.set_title('(d) applied-field local criterion, bias 0.9',loc='left')
fig.tight_layout(); fig.savefig('fig6_magnet_spike.png',dpi=150)
print(summ)
