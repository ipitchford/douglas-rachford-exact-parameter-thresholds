# Independent exact check of the rational three-dimensional instance just above lambda* (Fractions only).
from fractions import Fraction as Fr
lam=Fr('1.396642'); B=Fr('-0.8813'); p=1+B; E=Fr('1.3913'); sV=Fr('3.772'); sM=Fr(400)
V=sV**2; M=sM**2
W=(B-E)*E; U=((B-E)**2-(lam-1)*V)/lam; C=E**2-U*W/V
e1=[1,0,0]
add=lambda *vs:[sum(c) for c in zip(*vs)]; sc=lambda k,u:[k*x for x in u]; ip=lambda u,v:sum(x*y for x,y in zip(u,v))
v=[0,sV,0]; u=[0,U/sV,sM]; Z=[0,W/sV,C/sM]
m1=add(sc(B,e1),u,v); m2=add(sc(E,e1),u)
w1=add(sc(2,e1),sc(1+lam,u),sc(lam,v),Z)
def prox_f(w): return [w[0]/2,w[1],w[2]]       # f(X)=X1^2/2, unit parameter, gamma=beta=1
def prox_r_check(vin,slope):                    # r = max{0,<m1,X>,<m2,X>}; verify vin - y = slope in subdiff r(y)
    y=[a-b for a,b in zip(vin,slope)]
    vals={'0':Fr(0),'m1':ip(m1,y),'m2':ip(m2,y)}; mx=max(vals.values())
    act=[k for k in vals if vals[k]==mx]
    return y,vals,act
w=w1; ds=[]
for i,slope in enumerate((m1,m2)):
    x=prox_f(w); refl=[2*a-b for a,b in zip(x,w)]
    y,vals,act=prox_r_check(refl,slope)
    # slope must be a convex combination of the active gradients: here slope itself must be active
    key='m1' if slope is m1 else 'm2'
    assert key in act, (i,vals)
    d=[a-b for a,b in zip(x,y)]; ds.append(d)
    print(f'eval {i+1}: active planes {act}, values', {k:float(val) for k,val in vals.items()})
    w=[a-lam*b for a,b in zip(w,d)]
gap=(1+lam)**2*ip(ds[1],ds[1])-ip(w1,w1)
print('squared gap',float(gap),' relative',float(gap/ip(w1,w1)))
assert gap>0
print('PASS')
