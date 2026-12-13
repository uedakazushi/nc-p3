"""Four witnesses on the common kernel locus with X_1 zero, over Q."""
from sympy import Matrix, Rational
from verify_double_site_odd_matrix import system


def tr(a,b,c):
    return Matrix([[a,b],[c,-a]])


def verify():
    v,e=Matrix([1,0]),Matrix([0,1])
    r=Rational
    samples=[
        (v,0,(2,3,7,0),tr(1,r(3,2),r(1,2)),tr(2,1,3),32),
        (v,1,(2,3,8,2),tr(1,r(3,4),r(3,2)),tr(2,2,1),26),
        (v,1,(2,3,5,3),tr(1,r(1,2),r(3,2)),tr(1,0,0),28),
        (e,1,(4,1,5,3),tr(0,1,1),tr(0,2,1),32)]
    for i,(m,d,w,t0,t2,rank) in enumerate(samples):
        U,W=Matrix([[2,3],[4,d]]),Matrix(2,2,w)
        L=[e*v.T,U,W.T,m*e.T]
        T=[t0,tr(2,3,1),t2,tr(6,3,9)]
        assert U.T*m==W.T*v
        assert U.det()!=0 and W.det()!=0
        assert (v*(W*e).T==U*e*m.T)==(i==0)
        if i==1:
            assert W[1,:]==2*U[1,:]
        if i==2:
            assert t2==2*v*m.T-Matrix.eye(2)
        H=system(L,T)[0]
        assert H.to_DM().rank()==rank
        print('PASS over Q: family',i+1,'rank',rank)


if __name__=='__main__':
    verify()
