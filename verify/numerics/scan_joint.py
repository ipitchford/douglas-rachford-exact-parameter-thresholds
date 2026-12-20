# Numerical map of the joint (t, lambda) region, N=2..10, using the independent reduced PEP.
import json, sys, time
from redpep import redpep
TH=-5e-6
ts=[0.25,0.5,0.75,0.9,1.0,1.25,1.5,1.75,2.0,2.25,2.5,2.75,2.8384,3.0,3.5,4.0,5.0,6.0]
lams=[round(0.1+0.05*k,4) for k in range(31)]
out={}
t0=time.time()
for t in ts:
    for lam in lams:
        row={}
        for n in range(2,11):
            try: v,st=redpep(n,t,lam); row[n]=[v,st]
            except Exception as ex: row[n]=[None,str(ex)[:60]]
        bad=[n for n in row if row[n][0] is not None and row[n][0]<TH]
        out[f"{t},{lam}"]=row
        print(f"t={t} lam={lam} fail_N={bad} {time.time()-t0:.0f}s",flush=True)
    json.dump(out,open('scan_joint.json','w'))
print("DONE",time.time()-t0)
