"""Rational lower and upper tests on either side of a finite threshold."""
from forms import pd, require, rows, dot, unpack

SCALE=10**8

def check(n,data):
    L,U,y,den,xz=data
    require(0<284*SCALE//100<L<U and den>0 and U-L<=1000,'bracket')
    A=rows(n);h=n*(2*n+1)
    require(len(y)==len(A) and min(y)>0 and len(xz)==h+4*n,'dimensions or multipliers')
    # Sum the oriented tangent inequalities. Check all cancellations.
    v=[0]*h; v[0]=den*L
    z0=[2*n*den]+[0]*(4*n-1)
    x=xz[:h]; z=xz[h:]
    for (a,r,b),w in zip(A,y):
        for j,p in enumerate(b):z0[j]-=w*p
        for j,(p,q) in enumerate(zip(a,r)):
            if p or q:v[j]-=w*(p*L+q*SCALE)
        require(U*(dot(a,x)+dot(b,z))+SCALE*dot(r,x)>0,'upper slack')
    require(not any(z0),'axial cancellation')
    pd(unpack(v,2*n,True),'lower residual')
    pd(unpack(x,2*n),'upper Gram')
    require(x[0]+2*n*z[0]<0,'upper violation')
