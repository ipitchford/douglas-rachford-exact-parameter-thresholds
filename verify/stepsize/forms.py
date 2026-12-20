"""Integer coefficient arrays shared by the certificate reader and generators."""
def require(ok, why):
    if not ok:
        raise ValueError(why)

def dot(u, v):
    return sum(x*y for x,y in zip(u,v,strict=True))

def basis(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]

def pack(n):
    return [(i,j) for i in range(n) for j in range(i,n)]

def unpack(x, n, dual=False):
    a=[[0]*n for _ in range(n)]
    for v,(i,j) in zip(x,pack(n),strict=True):
        a[i][j]=a[j][i]=v*(2 if dual and i==j else 1)
    return a

def pd(M, name):
    # Fraction-free symmetric elimination. Each pivot is a leading determinant.
    n=len(M)
    require(n>0 and all(len(r)==n for r in M) and
            all(M[i][j]==M[j][i] for i,j in pack(n)),name+' shape')
    a=[r[:] for r in M]
    last=1
    for k in range(n):
        p=a[k][k]
        require(p>0,f'{name} pivot {k}')
        for i in range(k+1,n):
            for j in range(i,n):
                v,rem=divmod(p*a[i][j]-a[k][i]*a[k][j],last)
                require(not rem,name+' division')
                a[i][j]=v
        last=p

def rows(n):
    # Gram variables in order e, v_1,...,v_{n-1}, a_1,...,a_n. Local d denotes v.
    # Axial corrections E,D_1,...,D_{n-1}, A_1,...,A_n,H_1,...,H_n,F_1,...,F_n.
    q=2*n
    I=basis(q); O=[0]*q
    d=I[1:n]+[O]; a=I[n:]
    w=[I[0]]
    sub=lambda x,y:[i-j for i,j in zip(x,y,strict=True)]
    for k in range(n-1):
        w.append(sub(w[-1],d[k]))
    x=[sub(w[i],a[i]) for i in range(n)]
    Z=basis(4*n); E=Z[0]; D=Z[1:n]+[[0]*(4*n)]
    A=Z[n:2*n]; H=Z[2*n:3*n]; F=Z[3*n:]
    pairs=pack(q)
    def form(u,v):
        return [u[i]*v[j]+(u[j]*v[i] if i!=j else 0) for i,j in pairs]
    out=[]
    for g in (0,1):
        for j in range(n):
            u=sub(d[j],a[j]) if g else a[j]
            U=sub(D[j],A[j]) if g else A[j]
            f=F if g else H
            for i in [*range(n),n]:
                if i==j: continue
                # row j, target i (i=n denotes the star)
                gap=i-j if i<n else n-j-g
                v=sub(x[j],d[j]) if g else x[j]
                r=O if g else sub(O,a[j])
                b=[gap*v0-v1 for v0,v1 in zip(U,f[j])]
                if i<n:
                    v=sub(v,sub(x[i],d[i]) if g else x[i])
                    if not g:r=sub(r,sub(O,a[i]))
                    b=[p+q0 for p,q0 in zip(b,f[i])]
                out.append((form(u,v),form(u,r),b))
        if not g:
            for h in H:out.append(([0]*len(pairs),[0]*len(pairs),h))
        else:
            b=[f+e-a0-sum(ds) for f,e,a0,*ds in zip(F[-1],E,A[-1],*D)]
            out.append(([0]*len(pairs),[0]*len(pairs),b))
    return out
