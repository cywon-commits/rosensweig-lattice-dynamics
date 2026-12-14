import numpy as np, json, sys, time
exec(open('nonuni.py').read().split("rng=")[0].replace("sys.argv[1]","'0.975'").replace("sys.argv[2]","'0.125'"))
d=json.load(open('nonuni_0.975_0.125.json')); h=np.array(d['h'])
log=[]
for rnd in range(12):
    seq=[h]
    for i in range(40): seq.append(m.T(seq[-1]))
    d1=seq[-1]-seq[-2]; d0=seq[-2]-seq[-3]
    lam=float(np.dot(d1,d0)/np.dot(d0,d0))
    h=seq[-1]+d1*lam/(1-lam)
    res=np.max(np.abs(m.T(h)-h))
    log.append((rnd,lam,res)); print(rnd,lam,res); sys.stdout.flush()
    if res<1e-9: break
d['h']=h.tolist(); d['aitken']=log; d['lam_pin']=log[0][1]
json.dump(d,open('nonuni_0.975_0.125.json','w'))
