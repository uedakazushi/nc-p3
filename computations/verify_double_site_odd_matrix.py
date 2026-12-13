"""Length two marked contraction. A shear over Q and all odd coefficients."""
from itertools import product
import sympy as sp


def pencil_data():
    t = sp.Symbol("t")
    r = sp.Rational
    L = [sp.Matrix([[a,b],[c,d]]) for a,b,c,d in
         [(1,2,3,5),(2,1,4,7),(2,-1,3,1),(4,7,-2,1)]]
    T = [sp.Matrix([[a,b],[c,-a]]) for a,b,c in
         [(3,r(-22,5),-1),(4,r(30,17),2),
          (r(-145,22),r(15,11),2),(r(527,60),r(34,15),2)]]
    T[0] += t*T[2].T
    return L,T,t


def pencil():
    L,T,t = pencil_data()
    return (*system(L,T),t)


def system(L,T,modulus=None,*,check_base=True):
    x = sp.symbols('x:4')
    v = sp.symbols('v:8')
    q = sp.symbols('q:24')
    h = [sp.Matrix(v[2*i:2*i+2]) for i in range(4)]
    Z = []
    for i in range(4):
        U = T[i]*x[i]
        for j in range(2):
            k = 6*i+3*j
            a,b,c = q[k:k+3]
            U += sp.Matrix([[a,b],[c,-a]])*h[i][j]
        Z.append(U)
    F,E,D = [],[],[]
    for i in range(4):
        j = (i+1)%4
        F.append(x[j]*L[i-1]*h[i]+Z[i]*h[j])
        E.append(x[i]*L[j].T*h[j]+Z[j].T*h[i])
        D.append((h[i].T*L[i]*h[j])[0])
    S = sum(F[i].dot(F[i+2])-E[i].dot(E[i+2]) for i in range(2)).expand()
    for i in range(2):
        e = S.coeff(x[i]).coeff(x[i+2]).expand()
        if not check_base:
            continue
        if modulus is None:
            assert e==0
        else:
            assert sp.Poly(e,*sorted(e.free_symbols,key=str),modulus=modulus).is_zero

    def odd(P):
        a = sp.Poly(P,*x,*v)
        return sp.Matrix([a.coeff_monomial(x[i]*h[(i+1)%4][j]*h[(i+2)%4][k]*h[(i+3)%4][l])
                          for i,j,k,l in product(range(4),range(2),range(2),range(2))])
    C = [(D[i]*x[(i+2)%4]-D[(i+1)%4]*x[i])*v[2*((i+3)%4)+j]
         for i in range(4) for j in range(2)]
    A = odd(S).jacobian(q).row_join(sp.Matrix.hstack(*map(odd,C)))
    V = S.subs(dict.fromkeys(x,0))
    for i in range(4):
        V -= S.coeff(x[i]).coeff(x[(i+1)%4])*D[i]
    return A, V, D[0]*D[2]-D[1]*D[3], q, v


def verify():
    A,V,R,q,v,t = pencil()
    assert A.shape==(32,32)
    root = sp.Rational(48527578,254452315)
    det = A.to_DM().det().as_expr()
    assert sp.cancel(det - sp.Rational(1048576,17903468100001)*
                     (254452315*t-48527578)**4)==0
    B = A.subs(t,root)
    assert B.to_DM().rank()==28

    def coeffs(P):
        p = sp.Poly(P,*v)
        return sp.Matrix([p.coeff_monomial(sp.prod(v[2*i+j] for i,j in enumerate(idx)))
                          for idx in product(range(2),repeat=4)])
    K = sp.Matrix.hstack(*B.nullspace())
    assert K[:24,:].rank()==4
    V0 = V.subs(t,root).subs(dict.fromkeys(q,0))
    assert coeffs(R).row_join(coeffs(V0)).rank()==2
    print("PASS over Q: shear determinant, rank 28, injective kernel projection, nonzero constant obstruction.")


def check_line():
    # A projective line on the trace quadric. All coefficients are integral.
    s,t = sp.symbols("s t")
    M = [(9,0,9,0),(-9,-3,3,0),(0,9,9,-3),(-7,-3,3,-6)]
    N = [(12,-24,-12,-24),(36,-36,12,36),(-12,12,24,36),(-19,-15,-12,-36)]
    L = [s*sp.Matrix(2,2,m)+t*sp.Matrix(2,2,n) for m,n in zip(M,N)]
    B = constant_matrix(L)
    assert B.subs({s:1,t:0}).rank()>=6
    g = sp.Integer(0)
    for a,i,j in product(range(16),range(16),range(1,13)):
        g = sp.gcd(g,B[a,0]*B[i,j]-B[a,j]*B[i,0])
        if g.is_nonzero and g.is_number:
            break
    assert g.is_number and g!=0
    print("PASS over Q: rank at least six at one point, 2-minors without a common zero on the line.")


def constant_matrix(L):
    X = [L[i].T*L[i+2]-L[i+1]*L[(i+3)%4].T for i in range(2)]
    assert all(x.trace().expand()==0 for x in X)
    basis = [sp.Matrix([[1,0],[0,-1]]),sp.Matrix([[0,1],[0,0]]),
             sp.Matrix([[0,0],[1,0]])]
    columns = []
    for i in range(4):
        for A in basis:
            Y = X[i%2]*A-A*X[i%2]
            columns.append((i,Y.T if i<2 else Y))
    def row(idx):
        h = [sp.eye(2)[:,j] for j in idx]
        D = [(h[i].T*L[i]*h[(i+1)%4])[0] for i in range(4)]
        vals = [D[0]*D[2]-D[1]*D[3]]
        # In -D_{i+1} F_i F_{i+2} take T_{i+2}, and in
        # D_{i+3} E_i E_{i+2} take T_{i+3}.
        for j,A in columns:
            vals.append(-D[j-1]*(L[(j+1)%4]*h[j-2]).dot(A*h[(j+1)%4])
                        +D[j]*(L[(j+2)%4].T*h[(j+2)%4]).dot(A.T*h[j-1]))
        return [v.expand() for v in vals]
    return sp.Matrix([row(idx) for idx in product(range(2),repeat=4)])


if __name__=="__main__":
    verify()
    check_line()
