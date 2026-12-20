"""Exact proof of E_1 >= E_N for every N >= 11 at t=71/25."""
from forms import basis, pd, require

DEN=242*10**9

def signs(pair,n):
    require(len(pair)==2,'pair')
    for M in pair:
        require(len(M)==n and all(len(r)==n for r in M),'block size')
        require(all(M[i][j]<=0 for i in range(n) for j in range(n) if i!=j),'edge sign')

def remainder(k,m,pair):
    n=m+1
    for M in pair:
        require([sum(r) for r in M]==[2*DEN]*m+[0],'row sums')
        require([sum(c) for c in zip(*M)]==[2*(1-k)*DEN]+[0]*(m-1)+[2*(k+m-1)*DEN],'column sums')
    # Coordinates w_start, d_end, a_end, m differences d_j-d_end,
    # m differences a_j-a_end. No restrictions on w_start or d_end.
    q=2*m+3; I=basis(q);w=[I[0]]
    def add(u,v,f=1):
        return [x+f*y for x,y in zip(u,v)]
    d=[add(I[1],I[3+j]) for j in range(m)]+[I[1]]
    a=[add(I[2],I[3+m+j]) for j in range(m)]+[I[2]]
    for j in range(m):w.append(add(w[-1],d[j],-1))
    b=[add(u,v,-1) for u,v in zip(d,a)]
    Z=[add([71*p for p in r],s,-96) for r,s in zip(w,a)]
    Y=[[71*(p-u-v) for p,u,v in zip(r,s,t)] for r,s,t in zip(w,a,d)]
    R=[[0]*q for _ in range(q)]
    def product(u,v,c):
        for i,x in enumerate(u):
            if x and c:
                for j,y in enumerate(v):
                    R[i][j]+=c*x*y
                    R[j][i]+=c*x*y
    for i,sg in [(0,1),(m,-1)]:
        product(w[i],w[i],71*DEN*sg)
        product(d[i],d[i],71*DEN*sg*((k+i)**2-1))
    for M,L,V in zip(pair,(a,b),(Z,Y)):
        for i,r in enumerate(M):
            for j,c in enumerate(r):product(L[i],V[j],-c)
    require(not any(R[0]+R[1]),'free coordinates')
    return [r[2:] for r in R[2:]]

def check(data):
    prefix,tail=data
    require(len(prefix)==6 and len(tail)==3,'block count')
    for m,pair in enumerate(prefix,10):
        signs(pair,m+1)
        pd(remainder(1,m,pair),f'prefix {m}')
    for pair in tail:signs(pair,7)
    # For k>=11 the evaluated pair is a nonnegative
    # combination of the three stored pairs, preserving the edge signs.
    tables=[]
    for k in (0,1,-1):
        coeff=[(k-11)**2,22*(k-11),121]
        pair=[[[sum(c*P[l][i][j] for c,P in zip(coeff,tail))
                for j in range(7)] for i in range(7)] for l in range(2)]
        tables.append(remainder(k,6,pair))
    bernstein(tables)

def bernstein(tables):
    # For f(k)=A+B k+C k^2, values a,b,c at 0,1,-1 give
    # r=[2a,b-c,b+c-2a]=2[A,B,C]. The congruence divides by k^d.
    # After checking the degree, reverse through index d and pad with
    # zeroes: 2f(k)/k^d = p + q/k + u/k^2 = p + q v/11 + u v^2/121.
    # In degree-two Bernstein form at v=11/k this has control values
    # p, p+q/22, p+q/11+u/121. Multiplication by 242 clears both
    # denominators: 242/22=11, 242/11=22 and 242/121=2.
    Bs=[[[0]*13 for _ in range(13)] for _ in range(3)]
    for i in range(13):
        for j in range(13):
            a,b,c=[M[i][j] for M in tables]
            r=[2*a,b-c,b+c-2*a]
            d=int(i!=0)+int(j!=0)
            require(not any(r[d+1:]),'tail degree')
            p,q,u=(r[d::-1]+[0,0])[:3]
            for B,v in zip(Bs,[242*p,242*p+11*q,242*p+22*q+2*u]):
                B[i][j]=v
    for i,M in enumerate(Bs):pd(M,f'tail {i}')
