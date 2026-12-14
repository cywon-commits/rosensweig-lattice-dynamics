import numpy as np, json, sys
chi=float(sys.argv[1]); Nr=int(sys.argv[2]); Nz=int(sys.argv[3]); which=sys.argv[4]
d=json.load(open(f'ws_branch_chi{chi:g}.json'))['branch']
sys.argv=['x',str(chi),str(Nr),str(Nz),'1','1']
src=open('branch_ws.py').read().split("out=[]")[0]; exec(src)
pts=[]
if 'fold' in which:
    i=min(range(len(d)),key=lambda i:d[i]['r']); pts+= [d[j] for j in (i-1,i,i+1) if 0<=j<len(d)]
if 'last' in which: pts.append(d[-1])
for p in pts:
    a=np.zeros(N); a0=np.array(p['a']); a[:min(N,len(a0))]=a0[:N]
    a,r,ok,it=solve(p['A'],a,p['r'])
    print(f"chi={chi} A={p['A']:.3f} r(40,18)={p['r']:.6f} r({Nr},{Nz})={r:.6f} ok={ok} tip={a.sum():.4f} vs {p['htip']:.4f}")
