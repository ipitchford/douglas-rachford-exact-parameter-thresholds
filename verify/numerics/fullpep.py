# Worst-case ratio B_N(theta,lam) = sup c^2||d_N||^2 / ||w_1 - w_*||^2 in residual coordinates (p = d_N explicit).
# Full Gram of (p, e, v_1..v_{n-1}, a_1..a_n); all interpolation rows including the convex star values.
# Normalisation c^2||p||^2 = 1, minimise ||w_1||^2; B = 1/min. Numerical only.
import numpy as np, cvxpy as cp
def fullpep(n,theta,lam,tol=1e-11):
    s=1.0/theta; c=1+(n-1)*lam; m=2*n+1
    I=np.eye(m); p=I[0]; e=I[1]; v=[I[2+i] for i in range(n-1)]+[np.zeros(m)]; a=[I[n+1+i] for i in range(n)]
    G=cp.Variable((m,m),PSD=True); H=cp.Variable(n); Fv=cp.Variable(n)
    ip=lambda x,y: cp.sum(cp.multiply(G,np.outer(x,y)))
    kap=[1+(n-1-i)*lam for i in range(n)]
    W=[]; acc=e.copy()
    for i in range(n):
        W.append(acc.copy()); acc=acc-lam*v[i]
    w=[kap[i]*p+W[i] for i in range(n)]
    x=[w[i]-a[i] for i in range(n)]; d=[p+v[i] for i in range(n)]
    z=[x[i]-s*a[i] for i in range(n)]; y=[x[i]-d[i] for i in range(n)]; b=[d[i]-a[i] for i in range(n)]
    zero=np.zeros(m)
    Lh=[(a[i],z[i],H[i]) for i in range(n)]+[(zero,zero,0)]
    Lg=[(b[i],y[i],Fv[i]) for i in range(n)]+[(zero,zero,0)]
    cons=[ip(p,p)*c*c==1]
    for L in (Lh,Lg):
        for i in range(n+1):
            for j in range(n+1):
                if i==j: continue
                cons.append(L[i][2]-L[j][2]-ip(L[j][0],L[i][1]-L[j][1])>=0)
    w1=w[0]
    prob=cp.Problem(cp.Minimize(ip(w1,w1)),cons)
    prob.solve(solver="CLARABEL",tol_gap_rel=tol,tol_feas=tol,max_iter=10000)
    return 1/prob.value, prob.status
if __name__=="__main__":
    for (n,th,l) in [(2,1,1.38),(2,1,1.40),(2,1,1.45),(2,1,1.6),(6,2.8,1),(6,2.84,1),(6,2.9,1),(6,3.0,1),(5,3.0,1)]:
        B,st=fullpep(n,th,l); print(n,th,l,f"B-1={B-1:+.3e}",st,flush=True)
