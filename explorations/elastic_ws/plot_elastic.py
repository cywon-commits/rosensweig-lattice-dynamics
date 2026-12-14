import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
B,O,A,Y,MG,G='#257de0','#f47230','#00b894','#f2a600','#ee7fac','#008a17'; TXT='#333333'; GR='#9c9c9c'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':GR,'axes.labelcolor':TXT,
 'xtick.color':TXT,'ytick.color':TXT,'axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':2,'legend.frameon':False})
fig,ax=plt.subplots(2,2,figsize=(12.5,9))
M=json.load(open('maxwell_ws.json'))
cols={0.5:B,1.0:A,1.5:Y,2.0:O,3.0:MG,4.0:G}
for chi,col in cols.items():
    d=M[str(chi)] if str(chi) in M else M[chi]; R=np.array(d['rows']); i=d['i_fold']
    ax[0,0].plot(R[:i+1,0],R[:i+1,2],ls=(0,(4,2.5)),color=col,lw=1.4)
    ax[0,0].plot(R[i:,0],R[i:,2],'-',color=col,label=f'χ={chi:g}')
    ax[0,0].plot([d['rM']],[0],'o',color=col,ms=6)
ax[0,0].axhline(0,color=TXT,lw=1); ax[0,0].set_xlim(0.85,1.08); ax[0,0].set_ylim(-0.12,0.03)
ax[0,0].set_xlabel(r'$M/M_c$'); ax[0,0].set_ylabel(r'$\Delta F/A$  [$\sigma$]  (spike − flat)')
ax[0,0].legend(loc='lower left',fontsize=9); ax[0,0].set_title('(a) energy along the branch; ● Maxwell point',loc='left')
ch=np.array([float(k) for k in M]); rat=np.array([(1-M[k]['rM'])/(1-M[k]['rF']) for k in M])
ax[0,1].plot(ch,rat,'o-',color=O,ms=7,lw=1.5,label='WS cell, fully nonlinear')
ax[0,1].axhline(8/9,color=GR,lw=1.5,label='weakly nonlinear: 8/9')
ax[0,1].set_ylim(0.7,0.95); ax[0,1].set_xlabel('χ'); ax[0,1].set_ylabel(r'$(1-M_M/M_c)\,/\,(1-M_F/M_c)$')
ax[0,1].legend(loc='lower right',fontsize=9); ax[0,1].set_title('(b) Maxwell point relative to the fold',loc='left')
Bk=json.load(open('bulk_ws_merged.json'))
for e,col in zip(Bk[:4],[B,A,O,'#c4501a']):
    R=np.array(e['rows']); m=R[:,2]>0.002
    ax[1,0].plot(R[m,0],R[m,1],'o-',color=col,ms=5,lw=1.4,label=f"χ={e['chi']:g}, M/Mc={e['r']}: k*={e['kstar']:.3f}")
ax[1,0].set_xlim(0.7,1.14); ax[1,0].set_xlabel(r'lattice wavenumber $k/q_c$'); ax[1,0].set_ylabel(r'$\Delta F/A$ [$\sigma$]'); ax[1,0].legend(loc='lower left',fontsize=8.5)
ax[1,0].set_title('(c) energy vs lattice wavenumber (WS cell)',loc='left')
lab=[f"χ={e['chi']:g}\nM/Mc={e['r']}" for e in Bk[:4]]; rr=[e['B']/e['B_lead'] for e in Bk[:4]]
ax[1,1].bar(range(4),rr,color=[B,A,O,'#c4501a'],width=0.55)
for i,v in enumerate(rr): ax[1,1].text(i,v+0.02,f'{v:.3f}',ha='center',color=TXT)
ax[1,1].axhline(1,color=GR,lw=1.5); ax[1,1].set_xticks(range(4)); ax[1,1].set_xticklabels(lab)
ax[1,1].set_ylim(0,1.15); ax[1,1].set_ylabel(r'$B_{\rm num}\,/\,(\langle h^2\rangle q_c^2\sigma/4)$')
ax[1,1].set_title('(d) bulk modulus vs leading-order theory',loc='left')
fig.tight_layout(); fig.savefig('fig7_energy_elastic.png',dpi=150)
