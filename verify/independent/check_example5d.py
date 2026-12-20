# Independent exact check of the five-dimensional rational counterexample at t=2.83839 (Fractions only).
# Data: [w1, d_1..d_6, a_1..a_6, h_1..h_6, g_1..g_6]; s = 1/t; unit proximal parameter; unit relaxation.
import json, sys
from fractions import Fraction as Fr
ex=json.load(open(sys.argv[1]))
print('top-level lengths',[len(x) for x in ex])
w1=[Fr(c) for c in ex[0]]; d=[[Fr(c) for c in v] for v in ex[1]]; a=[[Fr(c) for c in v] for v in ex[2]]
h=[Fr(c) for c in ex[3]]; g=[Fr(c) for c in ex[4]]
s=Fr(100000,283839)
ip=lambda u,v: sum(x*y for x,y in zip(u,v)); sub=lambda u,v:[x-y for x,y in zip(u,v)]; sc=lambda k,u:[k*x for x in u]
n=6; w=[w1]
for i in range(n-1): w.append(sub(w[i],d[i]))
x=[sub(w[i],a[i]) for i in range(n)]            # x_i = prox_f(w_i), gradient a_i
z=[sub(x[i],sc(s,a[i])) for i in range(n)]
y=[sub(x[i],d[i]) for i in range(n)]            # y_i = x_i - d_i
b=[sub(d[i],a[i]) for i in range(n)]            # subgradient of r at y_i: (2x-w) - y = x - w + d = d - a
# check reflection identity: y_i = prox_r(2x_i - w_i) means 2x_i - w_i - y_i = b_i
for i in range(n): assert sub(sub(sub(sc(2,x[i]),w[i]),y[i]),b[i])==[0]*5
zero=[Fr(0)]*5
Lh=[(a[i],z[i],h[i]) for i in range(n)]+[(zero,zero,Fr(0))]
Lg=[(b[i],y[i],g[i]) for i in range(n)]+[(zero,zero,Fr(0))]
def mins(L):
    return min(L[i][2]-L[j][2]-ip(L[j][0],sub(L[i][1],L[j][1])) for i in range(7) for j in range(7) if i!=j)
mh=mins(Lh); mg=mins(Lg); gap=36*ip(d[5],d[5])-ip(w1,w1)
print('min smooth slack',float(mh),' min convex slack',float(mg),' 36|d6|^2-|w1|^2',float(gap))
print('relative gap',float(gap/ip(w1,w1)))
assert mh>0 and mg>0 and gap>0
# fixed point: star triple (0,0,0) in both lists means grad f(0)=0, 0 in dr(0): w*=0 fixed, D<=|w1|
print('PASS: strict interpolation (42 ordered pairs each list incl. star) and strict violation')
