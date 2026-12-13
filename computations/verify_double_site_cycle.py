"""Local and cyclic identities for four rank-one edges, over Q."""
import sympy as s

J=s.Matrix([[0,1],[1,0]])


def local():
    m,n,e,f,a,b,c,d=s.symbols('m n e f a b c d')
    N=s.Matrix([[1,e],[f,1]])
    l=(f*m-e*n)/2
    S=s.Matrix([[l,m],[n,-l]])
    R=s.Matrix([[-l,m],[n,l]])
    X=s.diag(-1,1)
    assert (N*S-R*N).expand()==s.zeros(2)
    assert S*X+X*R==s.zeros(2)
    Q=s.Matrix([[a,b],[c,d]])
    p,q,r=a+e*c,b+e*d,f*a+c
    t=d-a
    assert Q*s.Matrix([e,1])==s.Matrix([q-e*t,p+t]).expand()
    assert s.Matrix([p,q,r,t]).jacobian([a,b,c,d]).det().expand()==1-e*f
    target=s.Matrix([[m*r-n*q+n*e*t,m*t],[-n*t,-m*r+n*q-f*m*t]])
    assert (S*Q-Q*R-target).expand()==s.zeros(2)
    N=s.Matrix([[0,e],[f,1]])
    S=s.Matrix([[l,m],[0,-l]])
    R=s.Matrix([[-l,0],[n,l]])
    X=s.diag(-1,0)
    assert (N*S-R*N).expand()==s.zeros(2)
    assert S*X+X*R==s.zeros(2)
    target=s.Matrix([[m*(f*a+c)-n*(e*a+b),m*d],[-n*d,-2*l*d]])
    assert (S*Q-Q*R-target).expand()==s.zeros(2)
    assert (Q.T*s.Matrix([0,e]))==s.Matrix([e*c,e*d])
    assert (Q*s.Matrix([e,1]))==s.Matrix([e*a+b,e*c+d])
    print('PASS: two bases, outgoing coordinates and commutator in both cases.')


def cycles():
    m=s.symbols('m:4')
    w=[s.Matrix([-e,1]) for e in s.symbols('e:4')]
    a,b,c,d,e,f,g,h=s.symbols('a:h')
    D=[a*w[1]+b*J*w[3],e*w[2]+f*J*w[0],
       c*J*w[1]+d*w[3],g*J*w[2]+h*w[0]]
    def residual(i):
        j,k,l=[(i+t)%4 for t in (1,2,3)]
        return m[i]*J*D[i]*w[k].T+m[k]*D[k]*w[i].T*J-J*w[j]*D[j].T-w[l]*D[l].T*J
    for i,C in enumerate([s.Matrix([[m[0]*a-e,m[2]*c-f],[m[0]*b-g,m[2]*d-h]]),
                          s.Matrix([[m[1]*e-d,m[3]*g-c],[m[1]*f-b,m[3]*h-a]])]):
        L=(J*w[i+1]).row_join(w[(i+3)%4])
        R=w[i+2].row_join(J*w[i])
        assert (residual(i)-L*C*R.T).expand()==s.zeros(2)
    P=[s.Matrix([[a,b],[c,d]]),s.Matrix([[e,f],[g,h]])]
    P+=[J*P[0]*J,J*P[1]*J]
    n=s.symbols('n:4')
    rows=[P[i-1][:,1]+n[i]*P[i][1,:].T for i in range(4)]
    assert rows==[s.Matrix(v) for v in [(g+n[0]*c,e+n[0]*d),(b+n[1]*g,d+n[1]*h),
                                         (f+n[2]*b,h+n[2]*a),(c+n[3]*f,a+n[3]*e)]]
    print('PASS: both closure matrices and eight column equations.')


if __name__=='__main__':
    local()
    cycles()
