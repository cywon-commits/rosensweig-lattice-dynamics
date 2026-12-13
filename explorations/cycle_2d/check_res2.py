import numpy as np, sys, json, time
chi=float(sys.argv[1]); N=int(sys.argv[2]); targets=[float(v) for v in sys.argv[3].split(',')]
sys.argv=['x',str(chi),str(N)]
src=open('newton_branch.py').read().split("out=[]")[0]
exec(src)
a=np.zeros(K); r=1.0
Alist=list(np.linspace(0.01,max(targets),int(max(targets)/0.03)+1))
Alist=sorted(set(Alist)|set(targets))
for A in Alist:
    a,r,ok,it=solve(A,a.copy(),r)
    if A in targets:
        ev_e,ev_o=stability(a,r)
        h=h_of(a)
        print(f"N={N} A={A:.3f} r={r:.5f} slope={np.max(abs(dx(h,L))):.2f} lam_even={np.max(ev_e.real):.4f} top3={np.sort(ev_e.real)[::-1][:3].round(4)}"); sys.stdout.flush()
