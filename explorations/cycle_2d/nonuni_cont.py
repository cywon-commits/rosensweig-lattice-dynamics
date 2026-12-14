import numpy as np, json, sys, time
exec(open('nonuni.py').read().split("rng=")[0].replace("sys.argv[1]","'0.975'").replace("sys.argv[2]","'0.125'"))
d=json.load(open('nonuni_0.975_0.125.json')); h=np.array(d['h']); hist0=d['hist']
snap=[h.tolist()]
t=time.time()
for blk in range(8):
    h,n,ok,hist=m.iterate(h,alpha=1.0,tol=1e-9,maxit=600,record=True,blowup=8)
    hist0+= [(a,dd) for a,dd,_ in hist]; snap.append(h.tolist())
    print(blk, n, ok, hist[-1][1], round(time.time()-t)); sys.stdout.flush()
    if ok: break
d['h']=h.tolist(); d['hist']=hist0; d['ok']=ok; d['n']=len(hist0); d['snaps']=snap
json.dump(d,open('nonuni_0.975_0.125.json','w'))
