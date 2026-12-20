# Per-horizon numerical thresholds lambda_N(t): smallest lambda on a 0.025 grid in [0.1,1.6] where the
# independent reduced PEP finds minL < TH, refined by bisection to 1e-4. Numerical evidence only.
import json, time
from redpep import redpep
TH=-2e-5
def fails(n,t,l):
    try: v,st=redpep(n,t,l); return v is not None and v<TH
    except Exception: return None
ts=[0.1,0.25,0.5,0.75,0.9,1.0,1.1,1.25,1.5,1.75,2.0,2.25,2.5,2.6,2.7,2.75,2.8,2.8384,2.9,3.0,3.25,3.5,4.0,5.0,6.0]
res={}; t0=time.time()
for t in ts:
    res[t]={}
    for n in range(2,11):
        grid=[round(0.1+0.025*k,4) for k in range(61)]
        lo=None; hi=None
        for l in grid:
            f=fails(n,t,l)
            if f: hi=l; break
            lo=l
        if hi is None: res[t][n]=None; continue
        for _ in range(8):
            mid=(lo+hi)/2
            if fails(n,t,mid): hi=mid
            else: lo=mid
        res[t][n]=[lo,hi]
    bind=min((v[1],n) for n,v in res[t].items() if v)
    print(f"t={t} "+" ".join(f"N{n}:{res[t][n][1]:.4f}" if res[t][n] else f"N{n}:-" for n in range(2,11))+f"  min {bind} {time.time()-t0:.0f}s",flush=True)
    json.dump({str(k):v for k,v in res.items()},open('refine_joint.json','w'))
print('DONE')
