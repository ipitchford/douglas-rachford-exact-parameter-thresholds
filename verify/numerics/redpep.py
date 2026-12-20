# Independent reduced PEP (written from the paper text, generalised to relaxation lam).
# Decide sign of min L = ||w1||^2 - c^2||d_n||^2 over reduced data, normalised tr(G)<=1.
import numpy as np, cvxpy as cp
def redpep(n,t,lam,solver="CLARABEL"):
    s=1.0/t; c=1+(n-1)*lam
    m=2*n  # basis: e, v_1..v_{n-1}, a_1..a_n
    I=np.eye(m); e=I[0]; v=[I[1+i] for i in range(n-1)]+[np.zeros(m)]; a=[I[n+i] for i in range(n)]
    G=cp.Variable((m,m),PSD=True)
    E=cp.Variable(); D=[cp.Variable() for _ in range(n-1)]+[0]; A=[cp.Variable() for _ in range(n)]
    H=[cp.Variable() for _ in range(n)]; F=[cp.Variable() for _ in range(n)]
    ip=lambda x,y: cp.sum(cp.multiply(G,np.outer(x,y)))
    kap=[1+(n-1-i)*lam for i in range(n)]  # i zero-based: kappa_{i+1}
    W=[]; acc=e.copy()
    for i in range(n):
        W.append(acc.copy()); acc=acc-lam*v[i]
    Z=[W[i]-(1+s)*a[i] for i in range(n)]
    Y=[W[i]-a[i]-v[i] for i in range(n)]
    cons=[cp.trace(G)<=1]
    lists=[]
    # smooth list
    lists.append(dict(U=a,T=Z,R=H,c=A,l=kap))
    lists.append(dict(U=[v[i]-a[i] for i in range(n)],T=Y,R=F,c=[D[i]-A[i] for i in range(n)],l=[k-1 for k in kap]))
    for L_ in lists:
        for j in range(n):
            for i in list(range(n))+['*']:
                if i==j: continue
                if i=='*': Ti=np.zeros(m); Ri=0; li=0
                else: Ti=L_['T'][i]; Ri=L_['R'][i]; li=L_['l'][i]
                cons.append(Ri-L_['R'][j]+ip(L_['U'][j],L_['T'][j]-Ti)+L_['c'][j]*(L_['l'][j]-li)>=0)
    cons+= [h>=0 for h in H]
    cons.append(F[n-1]+E-lam*sum(D[:n-1])-A[n-1]>=0)
    obj=ip(e,e)+2*c*E
    p=cp.Problem(cp.Minimize(obj),cons)
    if solver=="CLARABEL": p.solve(solver="CLARABEL",tol_gap_rel=1e-12,tol_gap_abs=1e-14,tol_feas=1e-12,max_iter=5000)
    else: p.solve(solver="SCS",eps=1e-10,max_iters=100000)
    return p.value,p.status
if __name__=="__main__":
    import sys
    for (n,t,l) in [(2,1,1.39),(2,1,1.3966),(2,1,1.3967),(2,1,1.398),(2,1,1.40),(6,2.80,1),(6,2.835,1),(6,2.8380,1),(6,2.8388,1),(6,2.842,1),(6,2.85,1),(5,2.95,1),(5,3.0,1),(7,2.88,1),(7,2.89,1),(3,6.3,1),(3,6.4,1)]:
        try:
            val,st=redpep(n,t,l); print(f"n={n} t={t} lam={l} minL={val:+.3e} {st}",flush=True)
        except Exception as ex: print(n,t,l,'ERR',ex)
