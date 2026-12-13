import numpy as np, json, sys
d=json.load(open('newton_chi6.json')); br=d['branch']
targets=[float(v) for v in sys.argv[1].split(',')]
sys.argv=['x','6','384']
exec(open('newton_branch.py').read().split("out=[]")[0])
for At in targets:
    p=min(br,key=lambda b:abs(b['A']-At))
    h192=np.array(p['h']); hk=np.fft.rfft(h192)/192
    a=np.zeros(K); a[:95]=2*hk[1:96].real
    a,r,ok,it=solve(p['A'],a,p['r'])
    ev_e,ev_o=stability(a,r)
    print(f"N=384 A={p['A']:.3f} r192={p['r']:.5f} r384={r:.5f} ok={ok} lam_even(192)={p['lam_even']:.4f} lam_even(384)={np.max(ev_e.real):.4f}"); sys.stdout.flush()
