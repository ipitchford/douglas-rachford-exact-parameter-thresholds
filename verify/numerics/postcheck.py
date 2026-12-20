# Confirm each per-horizon threshold from refine_joint.json with the residual-coordinate PEP (fullpep):
# confirmed if B-1 < 1e-5 at lambda_N - 0.01 and B-1 > 1e-5 at lambda_N + 0.01. Then compute excess tables.
import json
from fullpep import fullpep
R=json.load(open('refine_joint.json'))
out={'thresholds':{},'excess':{}}
for t,row in R.items():
    out['thresholds'][t]={}
    for n,v in row.items():
        if v is None: out['thresholds'][t][n]=None; continue
        lam=v[1]
        try:
            lo=fullpep(int(n),float(t),lam-0.01)[0]-1; hi=fullpep(int(n),float(t),lam+0.01)[0]-1
        except Exception as ex: lo=hi=None
        ok= lo is not None and lo<1e-5 and hi>1e-5
        out['thresholds'][t][n]={'lambda':float(lam),'below':None if lo is None else float(lo),'above':None if hi is None else float(hi),'confirmed':bool(ok)}
        print(t,n,round(lam,4),lo,hi,ok,flush=True)
# excess beyond the thresholds
for th,lams in ((1.0,[1.3967,1.397,1.398,1.40,1.41,1.414]),):
    for l in lams:
        out['excess'][f'theta={th},lam={l}']={n:float(fullpep(n,th,l)[0]-1) for n in range(2,11)}
        print('excess',th,l,out['excess'][f'theta={th},lam={l}'],flush=True)
for th in [2.84,2.85,2.9,3.0,3.2]:
    out['excess'][f'theta={th},lam=1']={n:float(fullpep(n,th,1.0)[0]-1) for n in range(2,11)}
    print('excess',th,1,out['excess'][f'theta={th},lam=1'],flush=True)
json.dump(out,open('postcheck.json','w'),indent=1)
print('DONE')
