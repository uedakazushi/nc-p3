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


def mixed():
    """Extra columns in the one diagonal chart. Coefficients are local."""
    # C=1, h=0 gives the trace plane. Check h and the two
    # vanishing entries at delta=0 without dividing by m or n.
    N=s.Matrix([[1,e],[f,1]])
    R=N*S*N.inv()
    h=l+R[0,0]
    zero([h-(2*l-f*m+e*n)/(1-e*f)])
    sub={l:(f*m-e*n)/2}
    Z=(S*Q-Q*R).subs(sub)
    zero([Z[0,1]-m*(d-a),s.trace(Z)-(e*n-f*m)*(d-a)])
    # C=0, Z12 is independent of the two coefficients of a.
    N=s.Matrix([[0,e],[f,1]])
    Z=S*Q-Q*(N*S*N.inv())
    zero([Z[0,1]-m*d+n*(e*a+b)/f])
    print('PASS: mixed trace plane, two zero-delta entries and nilpotent constraints.')


def pivots():
    """Use the actual column equations, allowing independent even matrices."""
    from itertools import product
    e0,e2,alpha=s.symbols('e0 e2 alpha', nonzero=True)
    a01,a02,a21,a22,X,Y,U,V,S,T=s.symbols('a01 a02 a21 a22 X Y U V S T')
    # X,Y = P0[2], U=s21, V=s02, S=s01, T=s22.
    def entries(j,E,F,A,B,p,q,t):
        l,m,n=s.symbols(f'l{j} m{j} n{j}')
        M=s.Matrix([[l,m],[n,-l]])
        N=s.Matrix([[0,E],[F,1]])
        R=N*M*N.inv()

        def column(a,p,q,t):
            Q=s.Matrix([[a,t-E*a],[p/E,q/E]])
            return M*Q-Q*R

        return n,[column(a,p[i],q[i],t[i]) for i,a in enumerate([A,B])]

    n0,(D,G)=entries(0,e0,e2,a01,a02,[T,X],[0,Y],[S,V])
    n2,(B,F)=entries(2,e2,e0,a21,a22,[V,0],[X+Y/e0,0],[U,T])
    # P3[2]=-z22(0), B3[1]=z11(2), then use the two B'[2] equations.
    s11=D[0,0]
    s12=F[0,0]+D[0,1]
    q11=-D[1,1]-F[0,1]
    q12=-F[1,1]
    for i,k in product([False,True],repeat=2):
        sub={}
        if i:
            rows=[D[1,0],G[1,0]]
            cols=[a01,a02]
        else:
            sub[n0]=0
            rows=[X-alpha*q11,U-alpha*s11]
            cols=[X,U]
        if k:
            rows.extend([B[1,0],F[1,0]])
            cols.extend([a21,a22])
        else:
            sub[n2]=0
            rows.extend([Y-alpha*q12,V+(X+Y/e0)/e2-alpha*s12])
            cols.extend([Y,V])
        J=s.Matrix(rows).subs(sub).jacobian(cols)
        assert s.cancel(J.det()-(n0**2 if i else 1)*(n2**2 if k else 1))==0
    print('PASS: all four pivot determinants, including both zero cases.')


def original_rows(C):
    """Compare all odd rows in two frames, with formal even matrices."""
    from verify_double_site_odd_matrix import system
    from itertools import product
    e=list(map(s.Integer,[2,3,5,7]))
    N=[s.Matrix([[C if j%2==0 else 0,e[j]],[e[j-2],1 if j%2==0 else 0]])
       for j in range(4)]
    W=[s.eye(2),s.eye(2),N[3],N[0]]
    L=[W[j][:,0]*W[(j+1)%4][:,1].T for j in range(4)]
    S=[]
    for j in range(4):
        l,m,n=s.symbols(f'l{j} m{j} n{j}')
        S.append(s.Matrix([[l,m],[n,-l]]))
    T=[(W[j-1]*S[j]*W[j-1].inv()).T for j in [2,3,0,1]]
    H=system(L,T,check_base=False)[0]
    z=s.symbols("z:32")
    P,F,Z=[],[],[]
    q,aux=[],[None]*8
    for j in range(4):
        U,V=W[j-1],W[(j+1)%4]
        A=N[j]
        assert A==V.T*U
        R=A*S[j]*A.inv()
        Q=[s.Matrix(2,2,z[8*j+4*t:8*j+4*t+4]) for t in range(2)]
        P.append(s.Matrix.hstack(*[B.T*A[0,:].T for B in Q]))
        F.append(s.Matrix.hstack(*[B*A[:,1] for B in Q]))
        Z.append([S[j]*B-B*R for B in Q])
        for t in range(2):
            B=U*(W[j][t,0]*Q[0]+W[j][t,1]*Q[1])*V.T
            aux[2*((j+1)%4)+t]=s.trace(B)/2
            q.extend([(B[0,0]-B[1,1])/2,B[0,1],B[1,0]])
    cols=s.Matrix(q+aux)
    assert cols.jacobian(z).rank()==32
    rows=H*cols
    for j in range(4):
        k=(j+1)%4
        block=rows[8*(j-2)%32:8*(j-2)%32+8,:]
        change=s.kronecker_product(*(W[i].inv() for i in [j-1,j,k]))
        expect=[]
        for u,t,v in product(range(2),repeat=3):
            term=Z[j][t][u,v]
            if v==1:
                term+=P[j-1][t,u]
            if u==0:
                term-=F[k][t,v]
            expect.append(term)
        zero(change*block-s.Matrix(expect))
    print('PASS: all 32 odd equations with symbolic T and Q in frame C =',C)


def rank_twenty():
    """The full quadratic remainder, over a Laurent polynomial ring."""
    e=s.symbols('e:4',nonzero=True)
    r=[s.Integer(1),*s.symbols('r1:4',nonzero=True)]
    w,x,y,z=s.symbols('w x y z')
    L=s.symbols('L:4')
    M=s.symbols('M:4')
    N=[s.Matrix([[0,e[j]],[e[j-2],0]]) for j in range(4)]
    Q=[]
    for j in range(4):
        k=j-2
        pair=[]
        for i in [0,1]:
            a=[w*r[j],y/r[(j+1)%4]][i]/e[j]
            c=[y/r[j-1],x*r[k]][i]/e[j]
            d=[x*r[j],z/r[(j+1)%4]][i]/e[j]
            b=c*e[j]/e[k]+[r[j-1]*L[j],M[k]/r[k]][i]
            pair.append(s.Matrix([[a,b],[c,d]]))
        Q.append(pair)
    P=[s.Matrix.hstack(*[B.T*N[j][0,:].T for B in Q[j]]) for j in range(4)]
    F=[s.Matrix.hstack(*[B*N[j][:,1] for B in Q[j]]) for j in range(4)]
    for j in range(4):
        i=(j+1)%4
        alpha=r[i]/r[j]
        zero(F[i][:,1]-P[j-1][:,0])
        zero(F[i][:,0]-alpha*F[j][0,:].T)
        zero(P[j-1][:,1]-alpha*P[j][1,:].T)
    def value(t):
        H=[Q[j][t[j]] for j in range(4)]
        val=0
        for j in [0,1]:
            k=j+2
            factor=H[j].T*N[k]*H[k]-H[k]*N[k]*H[j].T
            val+=factor[t[j+1],t[j-1]]
        return val
    first=sum(r[j-2]*r[j-1]*L[j] for j in range(4))
    last=sum(M[j]/(r[j]*r[(j+1)%4]) for j in range(4))
    zero([value([0]*4)+w*first,value([1]*4)-z*last,
          value([0,1,0,1])+value([1,0,1,0])-x*first+y*last])
    for j in range(4):
        t=[0]*4
        t[j-2]=1
        zero([value(t)+w*M[j]+y*L[j],value([1-i for i in t])-x*M[j-2]-z*L[j-2]])
        t[j-1]=1
        h=r[(j+1)%4]/r[j]/e[j-1]-r[j]/r[j-1]/e[j]
        zero([value(t)-(x*y-w*z)*h])
    print('PASS: four diagonal cycles and all 15 quadratic coordinates modulo R.')


def nil_length():
    """Direct bigraded ranks. K0=(s,-pi*t), rescale row two by pi."""
    from itertools import combinations_with_replacement
    from sympy.polys.matrices import DomainMatrix
    # Columns are a Y index followed by an unordered K monomial.
    for d,expected in enumerate([3,8,10,0],1):
        mon=list(combinations_with_replacement(range(8),d))
        basis=[(i,t) for i in range(4) for t in mon]
        index={m:i for i,m in enumerate(basis)}
        gens=[[(2*i,2*j+1,1),(2*i+1,2*j,-1)] for i in range(2) for j in range(4)]
        gens.extend([[(0,0,1)],[(3,1,1)],[(2,0,1),(1,1,1)]])
        rows={}
        for t in combinations_with_replacement(range(8),d-1):
            for g in gens:
                rows[len(rows)]={index[i,tuple(sorted(t+(j,)))]:s.ZZ(v) for i,j,v in g}
        n=len(basis)
        rank=DomainMatrix(rows,(len(rows),n),s.ZZ).rank()
        # Mod out by Y times the first row of K (the radical).
        for i,t in basis:
            if t[0]<2:
                rows[len(rows)]={index[i,t]:s.ZZ.one}
        assert DomainMatrix(rows,(len(rows),n),s.ZZ).rank()-rank==expected
    print('PASS: square-zero ideal, lengths 3, 8, 10, 0 in bidegrees (1,1) to (1,4).')


if __name__=='__main__':
    odd()
    even()
    cycles()
    mixed()
    pivots()
    original_rows(0)
    original_rows(1)
    rank_twenty()
    nil_length()
