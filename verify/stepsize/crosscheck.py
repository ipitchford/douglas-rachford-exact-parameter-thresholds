"""Independent consistency checks on the finite encoding and endpoint derivative."""
from fractions import Fraction as F
from pathlib import Path
import json
from forms import dot,require,rows,pack
import endpoint as ep
from random import Random

def test_rows(n,s,rng):
    # Use literal original iterates, no reduced inequalities to compute expected values.
    def val():return rng.randint(-9,9)
    def vector():return [val() for _ in range(5)]
    def sub(u,v):return [a-b for a,b in zip(u,v)]
    w1=vector(); w=w1; d=[vector() for _ in range(n)]; a=[vector() for _ in range(n)]
    h=[val() for _ in d]; g=[val() for _ in d]
    p=d[-1]; z=[];y=[];b=[]
    for i in range(n):
        x=sub(w,a[i])
        z.append(sub(x,[s*u for u in a[i]]));y.append(sub(x,d[i]))
        b.append(sub(sub(x,a[i]),y[i]))
        w=sub(w,d[i])
    e=sub(w1,[n*u for u in p]); nil=[0]*5
    vectors=[e]+[sub(v,p) for v in d[:-1]]+a
    X=[dot(vectors[i],vectors[j]) for i,j in pack(2*n)]
    q=[dot(p,v) for v in vectors]+h+[v-dot(p,u) for v,u in zip(g,y)]
    require(X[0]+2*n*q[0]==dot(w1,w1)-n*n*dot(p,p),'objective')
    expected=[]
    for (u,V,f) in [(a,z,h),(b,y,g)]:
        U=u+[nil]; P=V+[nil]; vals=f+[0]
        for j in range(n+1):
            for i in range(n+1):
                if i==j or (u is b and j==n and i<n-1):continue
                expected.append(vals[i]-vals[j]-dot(U[j],sub(P[i],P[j])))
    encoded=[dot(r,X)+s*dot(dr,X)+dot(v,q) for r,dr,v in rows(n)]
    require(expected==encoded,'original slacks')

def derivative():
    p=json.loads(Path(__file__).with_name('center.json').read_text())
    _,J,_,_=ep.system(p)
    for j in range(len(p)):
        def values(k):
            r=p[:]; r[j]+=k
            return ep.system(r)[0]
        low,high=values(-1),values(1)
        # Each variable occurs at most quadratically on its own.
        require(all(a-b==2*r[j] for a,b,r in zip(high,low,J,strict=True)),'derivative column')

def shifted_system():
    # Mixed terms matter. Check the entire centered cubic at signed shifts
    # against direct multiplication, including the boundary of the tiny box.
    from math import prod
    import enclosure
    p = json.loads(Path(__file__).with_name('center.json').read_text())
    polys, _, _, _, _ = enclosure.expand(p, ep.K, ep.ALL, ep.ACTIVE)
    rng = Random(731)
    for size in (ep.K//ep.RADIUS, ep.K, 1):
        step = [rng.choice((-size,size)) for _ in p]
        values = ep.system([x+h for x,h in zip(p,step)])[0]
        for P, y in zip(polys,values,strict=True):
            total = sum(a*prod(step[i] for i in key)*ep.K**(3-len(key))
                        for key,a in P.items())
            require(total == ep.K**3*y, 'mixed polynomial terms')


def test_tail_index(offset=0):
    for n in list(range(11,41))+[10**20+j for j in range(6)]:
        m = 10+(n-11)%6
        start = m+1+offset
        require(10 <= m <= 15 and 11 <= start <= n and (n-start)%6 == 0, 'tail index')


def test_lift(fault=None):
    # Signed test in two dimensions, with independent axial data.
    n, s, M = 4, F(7,13), 23
    u = [2,-4,5,9,3,-6,3,1]
    t = [3,-2,4,-5,1,3,5,-1]
    H, Fval = [3,8,0,-1], [5,-6,9,-2]
    q = u+H+Fval
    X = [t[i]*t[j] for i,j in pack(8)]
    rank1 = [u[i]*u[j] for i,j in pack(8)]
    predicted = [dot(a,X)+s*dot(r,X)+dot(b,q)+F(dot(a,rank1)+s*dot(r,rank1),M*M)
                 for a,r,b in rows(n)]
    def sub(a,b):
        return [i-j for i,j in zip(a,b,strict=True)]
    lifted = [[x,F(y,M)] for x,y in zip(t,u)]
    p = [0,M]
    w = [t[0],n*M+F(u[0],M)]
    L = dot(w,w)-n*n*dot(p,p)
    require(L == X[0]+2*n*u[0]+F(u[0]**2,M*M)+(fault=='objective'), 'lift objective')
    Z,Y,A,B,g = [],[],lifted[n:],[],[]
    for i in range(n):
        d = [0,M] if i==n-1 else [t[i+1],M+F(u[i+1],M)]
        x = sub(w,A[i])
        Z.append(sub(x,[s*v for v in A[i]]))
        Y.append(sub(x,d))
        B.append(sub(d,A[i]))
        g.append(Fval[i]+dot(p,Y[i]))
        w = sub(w,d)
    for i in range(n-1):
        require(g[i] == Fval[i]+(n-1-i)*M*M+u[0]-sum(u[1:i+2])-u[n+i]
                +(fault=='drop'), 'dropped values')
    exact = []
    for slopes,points,vals in [(A,Z,H),(B,Y,g)]:
        slopes = slopes+[[0,0]]
        points = points+[[0,0]]
        for j in range(n+1):
            for i in range(n+1):
                if i==j or (vals is g and j==n and i<n-1):
                    continue
                exact.append((vals+[0])[i]-(vals+[0])[j]-dot(slopes[j],sub(points[i],points[j])))
    predicted[0] += (fault=='row')
    require(predicted == exact, 'lift slacks')


def test_gains(fault=None):
    # Isolate the change of smoothness and then the axial perturbation.
    n = 6
    delta, diff = F(3,11), F(2,15)
    v = [5,-7,3,-5,4,6,8,0,-1,4,6,2]
    X = [v[i]*v[j] for i,j in pack(12)]
    a = v[6:]+[0]
    step = [0]*12+[diff*t*t/2 for t in a[:-1]]+[0]*6
    o = list(range(5,-1,-1))
    d = [-3*delta]+[0]*5
    axial = [-delta]+d[:-1]+[t-delta*k for t,k in zip(d,o)]+[0]*6
    axial += [delta*(F(k*k,2)-1) for k in o]
    gain = [dot(b,step)-diff*dot(r,X) for _,r,b in ep.ALL]
    extra = [dot(b,axial) for _,_,b in ep.ALL]
    pairs = [(i,j) for j in range(7) for i in range(7) if i!=j]
    for r,(i,j) in enumerate(pairs):
        require(gain[r] == diff*(a[i]-a[j])**2/2+(fault=='smooth'), 'smooth gain')
        if j == n:
            continue
        if i == n:
            require(extra[42+r] == delta*(1+F(o[j]**2,2))+(fault=='star'), 'star gain')
        else:
            require(extra[42+r] == delta*(o[i]-o[j])**2/2+(fault=='convex'), 'convex gain')
    require(extra[-1] == delta+(fault=='last'), 'last gain')


def test_size_choice(short=False):
    """Realize the M^2 estimate in §5 on the actual n=3 upper test, via Gram data."""
    n = 3
    _, U, _, _, xq = json.loads(Path(__file__).with_name('brackets.json').read_bytes())['3']
    s = F(10**8, U)
    x, q = xq[:21], xq[21:]
    u = q[:6]
    correction = [u[i]*u[j] for i,j in pack(6)]
    slacks, gains = [], []
    for a, r, b in rows(n):
        slacks.append(dot(a,x)+s*dot(r,x)+dot(b,q))
        gains.append(dot(a,correction)+s*dot(r,correction))
    gap = -(x[0]+2*n*q[0])
    eta = [q[3*n+i]+u[0]-sum(u[1:i+2])-u[n+i] for i in range(n-1)]
    margin = min([gap]+slacks)
    penalty = max([u[0]**2]+list(map(abs,gains)))
    require(margin > 0, 'strict upper test')
    M2 = 1 + max([F(penalty,margin),0]+[F(-v,n-i-1) for i,v in enumerate(eta)])
    if short:
        M2 = F(u[0]**2,gap)  # forces equality instead of a violation
    require(gap*M2 > u[0]**2, 'lift size')
    require(all(M2*t+g > 0 for t,g in zip(slacks,gains,strict=True)), 'lift signs')
    require(all((n-i-1)*M2+v > 0 for i,v in enumerate(eta)), 'lift dropped')


def test_paper():
    """When the manuscript accompanies the verifier, bind numerical displays to data."""
    from hashlib import sha256
    import re
    root = Path(__file__).resolve().parent
    path = root.parent.parent/'paper'/'drparams.tex'
    if not path.is_file():
        print('Standalone verifier, manuscript comparisons skipped.')
        return
    tex = path.read_text(encoding='utf-8')
    def dataset(name):
        raw = (root/(name+'.json')).read_bytes()
        require(r'\cert{'+name+'.json}{'+sha256(raw).hexdigest()+'}' in tex, 'printed digest')
        return json.loads(raw)
    dataset('center')
    dataset('uniform')
    rows_n = {int(n): (int(l.replace('.','')),int(u.replace('.','')))
              for n,l,u in re.findall(r'^(\d+) & (\d\.\d{8}) & (\d\.\d{8})', tex, re.M)}
    require(rows_n == {int(n):tuple(data[:2]) for n,data in dataset('brackets').items()},
            'printed horizons')
    endpoints = re.findall(r'\b2\.\d{30}\b',tex)
    require([int(v.replace('.','')) for v in endpoints] == [ep.LOW,ep.HIGH],
            'printed endpoint')
    reduced = tex.replace(r'\color{rust}', '').replace(r'\bfseries ', '')
    low = ep.LOW*10**8//ep.DEC
    require(f'6 & 2.{low%10**8:08d} & 2.{low%10**8+1:08d}' in reduced and
            ep.HIGH*10**8 < (low+1)*ep.DEC, 'printed short interval')
    active = tex.split(r'\small\ttfamily',1)[1].split(r'\end{center}',1)[0]
    require(tuple(map(int,re.findall(r'\d+',active))) == ep.ACTIVE, 'printed rows')
    w,d,a,h,g = dataset('example')
    def numerators(row):
        out = [F(x)*10**24 for x in row]
        require(all(t.denominator == 1 for t in out), 'example scale')
        return ' & '.join(map(str,out))
    for label, row in zip(['w_1']+[f'{c}_{i}' for c in 'da' for i in range(1,7)], [w]+d+a, strict=True):
        for vec in (row[:3],row[3:]):
            require('$'+label+'$ & '+numerators(vec)+r'\\' in tex, 'printed vectors')
    for i, pair in enumerate(zip(h,g,strict=True),1):
        require(f'$i={i}$ & '+numerators(pair)+r'\\' in tex, 'printed values')
    print('Printed digests, intervals, selected rows and 77 example entries matched.')


if __name__=='__main__':
    rng=Random(20261220)
    for n in range(3,21):
        test_rows(n,F(n+3,2*n+1),rng)
    print('Original vs packed oriented inequalities matched on 18 signed examples.')
    derivative()
    shifted_system()
    print('All 152 Jacobian columns and three signed cubic shifts matched.')
    test_lift()
    test_gains()
    test_tail_index()
    print('Lift, perturbation and block indexing identities matched on test data.')
    test_size_choice()
    test_paper()
