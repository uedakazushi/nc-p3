"""Commuting pair reduction. All identities in rational function fields over Q."""
import sympy as s
l,m,n,e,f,a,b,c,d=s.symbols('l m n e f a b c d')
S=s.Matrix([[l,m],[n,-l]])
Q=s.Matrix([[a,b],[c,d]])


def zero(A):
    assert all(s.cancel(x)==0 for x in A),A


def odd():
    N=s.Matrix([[0,e],[f,0]])
    k=m*f/e
    R=s.Matrix([[-l,n*e/f],[k,l]])
    zero(N*S-R*N)
    Z=S*Q-Q*R
    zero(Z-s.Matrix([[2*l*a+m*c-k*b,m*d-n*e*a/f],
                     [n*a-k*d,n*b-2*l*d-n*e*c/f]]))
    zero([n*Z[0,0]+k*Z[1,1]-2*l*Z[1,0],Z[0,1]+e*Z[1,0]/f])
    zero(S*s.diag(-1,1)+s.diag(-1,1)*R-s.Matrix([[0,m-n*e/f],[k-n,0]]))
    zero(S*s.diag(-1,0)+s.diag(-1,0)*R-s.Matrix([[0,-n*e/f],[-n,0]]))
    print('PASS: odd positions, both ranks of the nonzero commutator and diagonal case.')


def even():
    N=s.Matrix([[1,e],[f,1]])
    R=N*S*N.inv()
    Z=S*Q-Q*R
    h=l+R[0,0]
    zero([Z[1,0]+h*(f*a+c)+R[1,0]*(d-a)])
    zero(N*N.adjugate()-s.eye(2)*(1-e*f))
    N=s.Matrix([[0,e],[f,1]])
    R=N*S*N.inv()
    k=(m*f-2*l-n/f)/e
    zero(R-s.Matrix([[-l-n/f,e*n/f],[k,l+n/f]]))
    Z=S*Q-Q*R
    zero([Z[1,0]-n*a-n*c/f+k*d,Z[1,1]-n*b+c*e*n/f+(2*l+n/f)*d])
    print('PASS: even positions, both missing coefficients and lower right entry.')


def cycles():
    # Each non-diagonal edge bounds both endpoints by one common line.
    A,B,C,D=[s.symbols(t+':4') for t in 'ABCD']
    P=[s.Matrix([[A[i],B[i]],[B[i-2],D[i]]]) for i in range(4)]
    F=[s.Matrix([[C[i],A[i-2]],[A[i],B[i]]]) for i in range(4)]
    X=[s.Matrix([C[i],B[i-2]]) for i in range(4)]
    Y=[s.Matrix([A[i-2],D[i]]) for i in range(4)]
    for i in range(4):
        j=(i+1)%4
        assert F[j][:,1]==P[i-1][:,0]
        assert F[i][0,:].col_join(P[i][1,:])==X[i].row_join(Y[i])
        assert F[j][:,0].T.col_join(P[i-1][:,1].T)==X[j].row_join(Y[i-1])
    print('PASS: opposite cycles in the fully commuting case.')


if __name__=='__main__':
    odd()
    even()
    cycles()
