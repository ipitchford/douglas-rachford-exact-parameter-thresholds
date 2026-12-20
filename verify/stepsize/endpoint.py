"""Exact contraction certificate for the six-step critical point."""
from fractions import Fraction as Q
import enclosure
from forms import require, rows, dot, unpack, pack, basis, pd

ACTIVE=(0,5,6,7,8,11,12,13,14,16,18,20,21,22,24,27,28,30,31,33,34,35,40,41,
        42,43,44,46,47,48,49,52,53,54,55,56,58,61,62,64,65,69,70,71,74,75,76,77,78)
K=10**80
RADIUS=10**35  # reciprocal
P=pack(12)
ALL=rows(6)
ACTIVE_ROWS=[ALL[i] for i in ACTIVE]

def jordan(G,S):
    return [dot(G[i],S[j])+dot(S[i],G[j]) for i,j in P]

def system(point):
    # Integer evaluation of K^3 P(point/K), K^2 DP(point/K).
    x=point[:78]; z=point[78:102]; y=point[102:-1]; s=point[-1]
    G=unpack(x,12)
    A=[[K*p+s*q for p,q in zip(a,r)] for a,r,b in ACTIVE_ROWS]
    B=[b for a,r,b in ACTIVE_ROWS]
    T=[r for a,r,b in ACTIVE_ROWS]
    v=[-dot(col,y) for col in zip(*A)]
    v[0]+=K*K
    S=unpack(v,12,True)
    u=[-dot(col,y) for col in zip(*T)]
    values=(jordan(G,S)+
            [K*(dot(a,x)+K*dot(b,z)) for a,b in zip(A,B)]+
            [K*K*(dot(c,y)-(12*K if j==0 else 0)) for j,c in enumerate(zip(*B))]+
            [K*K*(x[0]-K)])
    left=[jordan(unpack(l,12),S) for l in basis(78)]
    right=[jordan(G,unpack([-p for p in a],12,True)) for a in A]
    last=jordan(G,unpack(u,12,True))
    J=[list(l)+[0]*24+list(r)+[v0] for l,r,v0 in zip(zip(*left),zip(*right),last)]
    J+=[[K*t for t in a]+[K*K*t for t in b]+[0]*49+[K*dot(r,x)] for a,b,r in zip(A,B,T)]
    J+=[[0]*102+[K*K*t for t in c]+[0] for c in zip(*B)]
    J+=[[K*K]+[0]*151]
    return values,J,G,S

def inverse(J):
    # Fixed point arithmetic proposal, validated by exact multiplication below.
    D=10**42
    A=[[v*D//(K*K) for v in row]+[v*D for v in u] for row,u in zip(J,basis(152))]
    for i in range(152):
        k=max(range(i,152),key=lambda m:abs(A[m][i]))
        A[i],A[k]=A[k],A[i]
        p=A[i][i]
        require(p!=0,'singular Jacobian approximation')
        A[i]=[a*D//p for a in A[i]]
        for j,r in enumerate(A):
            if j!=i and r[i]:
                v=r[i]
                A[j]=[a-v*b//D for a,b in zip(r,A[i])]
    return D,[r[152:] for r in A]

G_MINOR=(0,6,8,11)
S_MINOR=(2,3,4,5,7,8,10,11)
DEC=10**30
LOW=2838388204771799191305150785606
HIGH=LOW+1


RHO = Q(1, RADIUS)
MARGIN = Q(1, 10**12)


def inverse_tests(vals, J, D, C):
    f = Q(max(map(abs, vals)), K**3)
    require(f < Q(1, 10**55), 'root residual')
    c = Q(max(sum(map(abs, r)) for r in C), D)
    require(c < 10**10, 'inverse norm')
    cols = [[(i, v) for i, v in enumerate(col) if v] for col in zip(*J, strict=True)]
    norm = max(sum(abs(sum(r[k]*v for k, v in col) - (K*K*D if i == j else 0))
                   for j, col in enumerate(cols)) for i, r in enumerate(C))
    err = Q(norm, K*K*D)
    require(err < Q(1, 4), 'inverse residual')
    return f, c, err


def transport(bounds, scalars, matrices, estimates):
    f, c, err = estimates
    require(all(v >= 0 for v in bounds.values()), 'negative allowance')
    require(f + RHO*bounds['Phi'] < Q(1, 10**30), 'Phi range')
    require(c*f < RHO/2, 'center displacement')
    require(c*f + err*RHO + c*RHO**2*bounds['remainder'] < RHO, 'self map')
    for tag in ('Jacobian', 'Hessian'):
        require(c*RHO*bounds[tag] < Q(1, 4) and
                err + c*RHO*bounds[tag] < Q(1, 2), tag+' contraction')
    for name, value in scalars.items():
        margin = value if name.startswith('weight-') else MARGIN
        require(value > 0 and (name.startswith('weight-') or value > margin), name+' center')
        require(RHO*bounds[name] < margin, name+' transport')
    for name, (M, scale) in matrices.items():
        shift, rem = divmod(scale*MARGIN.numerator, MARGIN.denominator)
        require(rem == 0, name+' scaling')
        pd([[v - (shift if i == j else 0) for j, v in enumerate(row)]
            for i, row in enumerate(M)], name)
        require(RHO*bounds[name] < MARGIN, name+' transport')


def interval(s):
    require(s*RADIUS > K and LOW*(s*RADIUS+K) < DEC*K*RADIUS
            < HIGH*(s*RADIUS-K), 'critical interval')
    tail_comparison(LOW, HIGH, DEC)


def tail_comparison(low, high, dec):
    require(0 < low < high and high*25 < 71*dec, 'tail comparison')


def enclosure_data(point):
    require(len(point) == 152 and max(map(abs, point)) < 100*K, 'point range')
    center = system(point)
    vals, J = center[:2]
    require(max(map(abs, vals))*10**55 < K**3, 'root residual')
    estimates = inverse_tests(vals, J, *inverse(J))
    expanded = enclosure.expand(point, K, ALL, ACTIVE)
    enclosure.compare(expanded, center, K)
    data = enclosure.derive(expanded, K, RHO, ACTIVE, G_MINOR, S_MINOR)
    return (*data, estimates)


def check(point, record):
    data = enclosure_data(point)
    bounds = data[0]
    transport(*data)
    interval(point[-1])
    require(enclosure.register(bounds) == record, 'bound transcript')
    return bounds
