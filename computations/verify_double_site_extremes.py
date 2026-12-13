"""Rank-one edges and the invertible symmetric chart at a double mark."""
from itertools import product
import sympy as s
from verify_double_site_odd_matrix import system


def tr(a,b,c):
    return s.Matrix([[a,b],[c,-a]])


def examples():
    v,e=s.eye(2)[:,0],s.eye(2)[:,1]
    r=s.Rational
    T=[tr(3,r(-75,4),-1),tr(4,18,2),tr(r(-26,75),r(-8,75),2),tr(r(2,9),r(4,9),2)]
    L=[r(4,9)*e*v.T,e*s.Matrix([[1,2]]),s.Matrix([[6,2],[9,3]]),s.Matrix([1,4])*v.T]
    yield L,T,24
    L=[e*v.T,e*e.T,v*s.Matrix([[3,1]]),s.Matrix([1,4])*v.T]
    T=[tr(3,4,2),tr(4,r(8,3),2),tr(6,4,8),tr(r(9,4),r(3,2),2)]
    yield L,T,32
    yield [e*v.T,e*e.T,v*e.T,v*v.T],[tr(3,4,2),tr(3,5,2),tr(6,4,8),tr(9,6,15)],32
    for i in range(2):
        M=s.Matrix([[3,2],[2 if i else 4,5]])
        T=[tr(1,2,4),tr(1,3,2) if i else tr(1,0,0),tr(1,4,2),
           tr(2,4,6) if i else tr(3,-1,-1)]
        yield [s.eye(2),s.eye(2),M,M.T],T,32 if i else 24


def verify():
    for i,(L,T,rank) in enumerate(examples()):
        H,V,R,q,v=system(L,T)
        assert H.to_DM().rank()==rank
        if i<3:
            assert all(A.rank()==1 for A in L)
            assert all(L[j-1].T.row_join(L[j]).rank()==2 for j in range(4))
            assert [L[j].T*L[j+2]==L[j+1]*L[(j+3)%4].T for j in range(2)]==[i>=1,i==2]
        else:
            assert L[2].det() and (L[2]==L[2].T)==(i==4)
        print('PASS over Q: chart',i+1,'rank',rank)
        if rank==24:
            B=s.Matrix.hstack(*H.nullspace())[:24,:]
            assert B.rank()==8
            Z=s.symbols('z:8')
            F=s.Poly(V.xreplace(dict(zip(q,B*s.Matrix(Z)))),*v)
            D=s.Poly(R,*v)
            first=D.monoms()[0]
            gs=[D.coeff_monomial(first)*F.coeff_monomial(m)-
                D.coeff_monomial(m)*F.coeff_monomial(first) for m in F.monoms()]
            forms=[s.hessian(g,Z) for g in gs]
            assert max(h.to_DM().rank() for h in forms)>=3
            assert s.Matrix.hstack(*(h.reshape(64,1) for h in forms)).to_DM().rank()>=2
            print('PASS: independent quadratic parts with one of rank at least three.')


def constant():
    a,b,c,d,h,u,w=s.symbols('a b c d h u w')
    M=s.Matrix([[a,b],[c,d]])
    L=[s.eye(2),s.eye(2),M,M.T]
    T=[tr(h,w,u),s.zeros(2),tr(h,u,w),s.zeros(2)]
    # Directly compute the variation of the constant term. No commutator
    # condition is needed for this linear map.
    rows=[]
    for k in [2,3,6,7]:
        z=[s.eye(2)[:,i] for i in list(product(range(2),repeat=4))[k]]
        D=[z[i].dot(L[i]*z[(i+1)%4]) for i in range(4)]
        V=0
        for i in (0,2):
            V-=D[i-1]*(L[(i+1)%4]*z[i-2]).dot(T[i]*z[(i+1)%4])
            V+=D[i]*(L[i-2].T*z[i-2]).dot(T[i].T*z[i-1])
        rows.append([D[0]*D[2]-D[1]*D[3]]+[s.diff(V,x) for x in (h,u,w)])
    P=s.Matrix(rows)
    assert P==s.Matrix([[c,2*c,-a,d],[d,0,c-b,0],[-a,0,0,c-b],[-b,2*b,-a,d]])
    assert s.expand(P.det()+4*(b-c)**2*M.det())==0
    print('PASS: constant term determinant over Q[a,b,c,d].')


if __name__=='__main__':
    verify()
    constant()
