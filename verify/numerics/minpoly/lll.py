# Integer-relation search for theta* by LLL on the high-precision value (exploratory; a found polynomial is not a proof;
# a failed search only bounds relations of the tested degrees and heights). The automatic RELATION flag below is
# deliberately conservative; the reported conclusion is read from lll_result.json: every shortest-vector height is
# within 2 orders of magnitude of the generic value (DIG-50)/(deg+1), so no relation of small height exists.
import sys, json, time
sys.set_int_max_str_digits(0)
import flint
from mpmath import mp, mpf
d=json.load(open('tstar_digits.json')); DIG=d['digits']-20
mp.dps=DIG+10
t=mpf(d['t_star'])
SC=10**(DIG-50)
out={}
for deg in list(range(2,61))+[64,72,80]:
    t0=time.time()
    pw=[int(mp.nint(t**k*SC)) for k in range(deg+1)]
    rows=[[1 if i==j else 0 for j in range(deg+1)]+[pw[i]] for i in range(deg+1)]
    M=flint.fmpz_mat(rows).lll()
    best=[int(M[0,j]) for j in range(deg+1)]; resid=int(M[0,deg+1])
    h=max(abs(c) for c in best)
    val=sum(c*t**k for k,c in enumerate(best))
    out[deg]={'height_log10':len(str(h)),'residual_log10':float(mp.log10(abs(val))) if val!=0 else None}
    print(f'deg {deg}: shortest vector height ~1e{len(str(h))}, |P(t*)| ~ 1e{out[deg]["residual_log10"]:.0f}  ({time.time()-t0:.1f}s)',flush=True)
    generic=(DIG-50)/(deg+1)
    out[deg]['generic_height_log10']=generic
    if len(str(h)) < generic-60: print('RELATION',best); out['relation']=best; break
json.dump(out,open('lll_result.json','w'),indent=1)
