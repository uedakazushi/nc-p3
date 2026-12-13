"""The commutator base over F13 and constant term tests over F101."""
import os
import subprocess
from random import Random
from itertools import product
import sympy as sp
from verify_double_site_odd_matrix import system

X = [[4,6,4,9,0,3,5,1,11,10,10,12,6,0],
     [1,8,4,4,9,1,12,9,6,2,3,7,5,7],
     [7,9,8,11,4,5,4,11,6,0,4,7,8,1]]
Y = [[9,9,1,12,3,9,9,9,1,6,9,6,9,5],
     [1,1,4,8,12,9,3,12,11,7,6,2,6,12],
     [8,12,8,1,11,4,0,11,10,3,9,12,12,4]]


def data(vectors):
    T = [sp.Matrix([[x,y],[z,-x]]) for v in vectors for x,y,z in (v[:3],v[3:6])]
    L = [sp.Matrix(2,2,l) for v in vectors for l in (v[6:10],v[10:14])]
    return L,T


def verify():
    abc = sp.symbols('a b c')
    z = sp.symbols('z:28')
    L,T = data((z[:14],z[14:]))
    eq = sp.Matrix([e for i in (0,1) for e in
                    T[i].T*T[i+2]-T[i+2]*T[i].T+L[i].T*L[i+2]-L[i+1]*L[(i+3)%4].T])
    P = sp.Matrix(X).row_join(sp.Matrix(Y))
    assert any(int(P[:,i:i+3].det())%13 for i in range(26))
    sub = dict(zip(z,P.T*sp.Matrix(abc)))
    assert all(sp.Poly(e.xreplace(sub),*abc,modulus=13).is_zero for e in eq)
    J = eq[:7,:].jacobian(z).xreplace(sub)
    H = system(*data([sp.Matrix(abc).T*sp.Matrix(B) for B in [X,Y]]),modulus=13)[0]

    def entries(M):
        return ','.join(str(sp.Poly(v,*abc,modulus=13).as_expr()) for v in M)
    code = ['ring r=13,(a,b,c),dp;', 'matrix H[32][32]='+entries(H)+';',
            'poly f=det(H);', 'poly g=factorize(f)[1][2];',
            'if (deg(g)==8 && f==3*g^4 && dim(std(jacob(g)))==0){print("OCTIC_OK");}']
    rng = Random(1729)
    for i in range(12):
        code.append('matrix J'+str(i)+'[7][7]='+entries(J[:,rng.sample(range(28),7)])+';')
    code.append('ideal I='+','.join('det(J'+str(i)+')' for i in range(12))+';')
    code.append('if (dim(std(I))==0){print("SMOOTH_OK");} quit;')
    p = subprocess.run([os.environ.get('SINGULAR_BIN','Singular'),'-q'],
                       input='\n'.join(code),text=True,capture_output=True,check=True)
    assert '?' not in p.stdout and 'OCTIC_OK' in p.stdout and 'SMOOTH_OK' in p.stdout,p.stdout
    print('PASS over F13: plane, Jacobian, determinant three times a smooth octic to power four.')


def combined(L):
    X = [L[i].T*L[i+2]-L[i+1]*L[(i+3)%4].T for i in range(2)]
    basis = [sp.Matrix([[1,0],[0,-1]]),sp.Matrix([[0,1],[0,0]]),
             sp.Matrix([[0,0],[1,0]])]
    columns = []
    for i in range(4):
        for A in basis:
            columns.append((i,A.T if i<2 else A))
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
    M = sp.Matrix([row(idx) for idx in product(range(2),repeat=4)])


    return M.col_join(sp.Matrix([[0]+[sp.trace(X[i%2]*A) if i==j else 0 for j in range(4) for A in basis] for i in range(4)]))


def planes(n):
    rng=Random(311)
    M=sp.Matrix(8,8,[rng.randrange(-5,6) for i in range(64)])
    X=sp.Matrix(8,n,[rng.randrange(-5,6) for i in range(8*n)])
    Y=(M-M.T)*X
    return X.col_join(Y[:4,:]).col_join(-Y[4:,:])


def matrices(arr):
    return [sp.Matrix(2,2,arr[4*i:4*i+4]) for i in range(4)]


def run(n,r,number):
    xs=sp.symbols('a:f')[:n]
    P=planes(n)
    assert any(int(P[j:j+n,:].det())%101 for j in range(17-n))
    L=matrices(P*sp.Matrix(xs))
    assert sp.trace(L[0].T*L[2]-L[1]*L[3].T).expand()==0
    B=combined(L)
    rng=Random(420)
    def enc(M):
        return ','.join(str(sp.Poly(t,*xs,modulus=101).as_expr()).replace('**','^') for t in M)
    code=['ring r=101,('+','.join(map(str,xs))+'),dp;','matrix M[20][13]='+enc(B)+';']
    for i in range(number):
        cols=rng.sample(range(1,13),r-1)
        rows=rng.sample(range(16,20),min(3,r//3))
        rows+=rng.sample(range(16),r-len(rows))
        # arbitrary rows
        if i%3:rows=rng.sample(range(16),r)
        code+=['matrix J%d[%d][%d]='%(i,r,r)+','.join('M[%d,%d]'%(j+1,k+1) for j in rows for k in [0]+cols)+';']
    code+=['ideal I='+','.join('det(J%d)'%i for i in range(number))+';','option(redSB);ideal G=std(I);if (dim(G)==0){print("CHECK_OK");} quit;']
    if n>=5:
        E=[L[i].T*L[i+2]-L[i+1]*L[(i+3)%4].T for i in range(n-4)]
        code[-2]=code[-2][:-1]+","+",".join(map(enc,E))+";"
    p = subprocess.run([os.environ.get('SINGULAR_BIN','Singular'),'-q'],
                       input='\n'.join(code),text=True,capture_output=True,check=True)
    assert '?' not in p.stdout and 'CHECK_OK' in p.stdout,p.stdout
    print('PASS over F101: vector dimension',n,'rank at least',r,'on the indicated locus.')


if __name__=='__main__':
    verify()
    assert combined(matrices(planes(5)[:,0])).rank()==13
    for n in range(2,7):
        run(n,max(6,11-n),60 if n<6 else 4)
