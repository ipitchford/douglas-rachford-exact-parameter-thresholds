"""Five-dimensional example checked directly using the two convex supports."""
from fractions import Fraction as F
from forms import require,dot

def check(data):
    # Tables are w1, residuals, smooth gradients, and values of the two supports.
    w,d,a,h,g=data
    require(len(w)==5 and all(len(r)==5 for r in d+a) and
            all(len(r)==6 for r in (a,d,h,g)),'example dimensions')
    w=list(map(F,w)); a=[list(map(F,row)) for row in a]; d=[list(map(F,row)) for row in d]
    h=list(map(F,h));g=list(map(F,g))
    t=F(283839,100000)
    def sub(x,y):return [u-v for u,v in zip(x,y,strict=True)]
    zero=[F(0)]*5
    rows_h=[(zero,zero,F(0))]
    rows_g=[(zero,zero,F(0))]
    gap=36*dot(d[5],d[5])-dot(w,w)
    require(gap>0,'example violation')
    for i in range(6):
        x=sub(w,a[i])
        z=sub(x,[v/t for v in a[i]])
        y=sub(x,d[i])
        b=sub(sub(x,a[i]),y)
        rows_h.append((z,a[i],h[i]))
        rows_g.append((y,b,g[i]))
        w=sub(w,d[i])
    minima=[]
    for L in (rows_h,rows_g):
        m=min(fi-fj-dot(uj,sub(vi,vj))
              for i,(vi,ui,fi) in enumerate(L)
              for j,(vj,uj,fj) in enumerate(L) if i!=j)
        require(m>0,'example interpolation')
        minima.append(m)
    return gap,minima
