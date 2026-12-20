# Independent symbolic check (SymPy) of the one-update identity (square) of the relaxation-endpoint proof,
# built directly from the paper's definitions on scalar coordinates (sum over an orthonormal basis).
import sympy as sp
s=sp.symbols('s')
w1,a1,a2,d1,d2=sp.symbols('w1 a1 a2 d1 d2')
lam=(1+2*s-s**2)/(1+s**2); c=1+lam
D0=1+s**2; D1=1+2*s-s**2; D2=1-2*s-s**2; Dl=(1-s)*D0*D1
q=4*(1-s)/D0; R=4*c*(2+lam-lam**2)/(lam*q); j=(2*lam**2+q-2)/lam
J=sp.Matrix([[2*lam+R/c,-R],[-j,2*c*(1-lam)+c*j]]); K=sp.Matrix([[2*c,-q],[-2*c,2*c+q]])
P=4*s**9-14*s**8-6*s**7-29*s**6+16*s**5-7*s**4-6*s**3-7*s**2+1
z=4*s/D0; h=2*s/(1-s); T=8*(1-s**2-2*s**3)/(D0*D1); m=(2*s**2+s+1)*(3*s**2-2*s+1)/(2*(1-s)*(1-s**2-2*s**3))
w2=w1-lam*d1
zz=[w1-2*a1,w2-2*a2]; bb=[d1-a1,d2-a2]; yy=[w1-a1-d1,w2-a2-d2]; aa=[a1,a2]
bil=lambda M,U,V: sum(M[i,k]*U[i]*V[k] for i in range(2) for k in range(2))
e=w1-c*d2; v=d1-d2
lhs=w1**2-c**2*d2**2
rhs=bil(J,aa,zz)+bil(K,bb,yy)+(e-z*v+h*a1)**2+T*(a2-m*a1)**2+16*P/(Dl**2*T)*a1**2
diff=sp.together(sp.expand(lhs-rhs))
num=sp.numer(diff)
print('identity residual numerator is zero:', sp.expand(num)==0)
# sign conditions of the flow lemma: nonpositive off-diagonals, nonnegative row/col sums on [0, s*]
for name,M in (('J',J),('K',K)):
    exprs={'-M12':-M[0,1],'-M21':-M[1,0],'r1':M[0,0]+M[0,1],'r2':M[1,0]+M[1,1],'t1':M[0,0]+M[1,0],'t2':M[0,1]+M[1,1]}
    for k,ex in exprs.items():
        f=sp.lambdify(s,sp.simplify(ex))
        vals=[f(sp.Rational(i,300)*sp.Rational(1,1)) for i in range(0,98)]
        print(name,k,'min on grid [0,0.3233]:',float(min(vals)))
ss=sp.nsolve(P,s,0.3245); print('s*=',ss,' lambda*=',sp.N(lam.subs(s,ss),20))
F=lambda L:5*L**9+5*L**8-38*L**7+10*L**6+49*L**5-103*L**4+336*L**3-232*L**2-144*L+16
print('F(lambda*)=',sp.N(F(lam.subs(s,ss)),5))
Ls=sp.symbols('L'); G=(1+s**2)*Ls-(1+2*s-s**2)
print('Res_s(P,G)/F =',sp.simplify(sp.resultant(P,G,s)/F(Ls)))
print('F irreducible over Q:',sp.Poly(F(Ls),Ls).is_irreducible)
