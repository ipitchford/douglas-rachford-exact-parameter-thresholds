# High-precision Newton refinement of the six-step endpoint system (reusing the verifier's integer evaluator),
# giving theta* = 1/sigma* to the requested number of digits (written to tstar_digits.json; the field name t_star is theta*).
# Usage: python refine.py ../../stepsize 2000. Exploratory: nothing here is used in a proof.
import sys, json, time
sys.set_int_max_str_digits(0)
sys.path.insert(0, sys.argv[1])
import endpoint
import flint
from mpmath import mp, mpf
K0=10**80
center=json.load(open(sys.argv[1]+'/center.json'))
DIG=int(sys.argv[2]) if len(sys.argv)>2 else 600
KN=10**DIG
endpoint.K=KN
pt=[c*(KN//K0) for c in center]
flint.ctx.prec=int(DIG*3.33)+400
for it in range(6):
    t0=time.time()
    vals,J,G,S=endpoint.system(pt)
    res=max(abs(v) for v in vals)
    print('iter',it,'log10 max|Phi| ~', len(str(res))-1-3*DIG, f'{time.time()-t0:.1f}s', flush=True)
    A=flint.arb_mat([[flint.arb(v) for v in row] for row in J])
    b=flint.arb_mat([[flint.arb(-v)] for v in vals])
    h=A.solve(b)
    def toint(a):
        m,e=a.mid().man_exp(); m=int(m); e=int(e)
        return m<<e if e>=0 else m>>(-e)
    step=[toint(h[i,0]) for i in range(152)]
    pt=[p+d for p,d in zip(pt,step)]
    if max(abs(d) for d in step)==0 or len(str(res))-1-3*DIG < -DIG+20: break
mp.dps=DIG
s=mpf(pt[-1])/KN; t=1/s
print('t* =', mp.nstr(t,80))
json.dump({'digits':DIG,'t_star':mp.nstr(t,DIG-20)},open('tstar_digits.json','w'))
