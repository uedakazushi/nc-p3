# 位数四の二平面

[交代階数四](../../sections/graded_fourth_balanced.tex)と[交代階数二の両純四次非零](../../sections/graded_fourth_two_pure.tex)の検算。本文の i を I と書く。リポジトリ直下で実行する。

## 交代階数四

最初の三行は T の可逆域で、純四次の三条件に共通分母を掛けたもの。次の行は交互語が零のときの同じ条件である。二変形は有理関数体での恒等式として検査し、特殊点での分母の消去は本文による。後半は重根二点と交互語零の表示で二次双対の三次と四次の関係を全挿入する。整数ガウス係数で得られた行列について法五で i=2 とする。階数の下界を得るにはこれで十分である。左右評価は Q(i) 上の斉次イデアルの次元と四次小行列式の恒等的消滅を使う。

```sh
python3 - <<'PY'
from itertools import product, combinations
from sympy import (Matrix, eye, I, symbols, factor, expand, cancel, diag,
                   kronecker_product, groebner)
from flint import nmod_mat
pairs=list(product(range(2),repeat=2))
def even(A):
    return Matrix([[A[2*j+s,2*i+t] for s,t in pairs] for i,j in pairs])
def pure(a,b,c,l=I):
    return Matrix([[0,a,l*a,b],[-a,0,l*b,c],[-l*a,-l*b,0,-l*c],[-b,-c,l*c,0]])
def defect(D):
    return [factor(x) for x in [D[0,2]+I*D[0,1],D[1,2]+I*D[0,3],D[2,3]-I*D[1,3]]]
a,b,c,d,e,h,r=symbols('a b c d e h r')
T=pure(a,b,c)
L=eye(4)[:,[0,3]]
def plane(s):
    return Matrix([[1,0],[0,1],[0,1],[s,0]])
for F,H in [(L,Matrix([[d,e],[-e,d]])),(L,Matrix([[d,e],[e,-d]])),
            (plane(0),diag(d,e))]:
    B=even(F*H*F.T)
    print([expand(cancel(z*(2*a*c-b*b))) for z in defect(B.T*T.inv()*B)])
u=Matrix([1,0,0,1])
v=Matrix([0,1,1,0])
U=pure(0,1,0)
B=even(u*Matrix([[a,b,c,d]]))
print(defect(B.T*U.inv()*B))
B=even(u*v.T-I*r*r*v*u.T)
assert defect(B.T*U.inv()*B)==[0]*3
def zero(A):
    assert all(cancel(x)==0 for x in A)
H=Matrix([[0,-I],[1,0]])
F=plane(h)
B=even(F*H*F.T)
D=-B.T*pure(a,b,1).inv()*B
zero(D-h*pure(2*a,2*I*b,-2,-I)/(2*a-b*b))
print('PASS: two deformations')
def validate(E,O):
    assert E.rank()==4 and O.rank()==2
    R=Matrix.zeros(6,16)
    for k,M in enumerate([E,O]):
        J=M.rref()[0][:M.rank(),:]
        for j in range(8):
            x,y=divmod(j%4,2)
            p=(x,y+2) if k else (x,y)
            if j>=4:
                p=(y+2,x) if k else (x+2,y+2)
            R[4*k:4*k+J.rows,4*p[0]+p[1]]=J[:,j]
    N=Matrix.hstack(*R.nullspace()).T
    for n,goal in [(3,4),(4,1)]:
        A=Matrix.vstack(*[kronecker_product(eye(4**j),N,eye(4**(n-2-j)))
                          for j in range(n-1)])
        entries=A.applyfunc(expand).subs(I,2).tolist()
        assert all(x.is_Integer for row in entries for x in row)
        assert nmod_mat([list(map(int,row)) for row in entries],5).rank()==4**n-goal
    x=symbols('x:4')
    for A in (kronecker_product(Matrix([x]),eye(4)),kronecker_product(eye(4),Matrix([x]))):
        M=R*A.T
        cubics=[expand(M[list(j),list(k)].det()) for j in combinations(range(6),3)
                for k in combinations(range(4),3)]
        assert groebner(cubics,*x,extension=I,order='grevlex').is_zero_dimensional
        if E[0,3]==0:
            for j in combinations(range(6),4):
                f=expand(M[list(j),:].det(method='domain-ge'))
                assert expand(f.subs({x[0]:1,x[1]:x[2]})).as_poly(x[3],x[2],extension=I).rem(
                    (x[3]**2-I).as_poly(x[3],x[2],extension=I)).is_zero
        else:
            for j in combinations(range(6),4):
                f=expand(M[list(j),:].det(method='domain-ge'))
                assert expand(f.subs({x[2]:0,x[3]:0}))==0
for s in (0,1,-1):
    F=plane(0)
    A=s*F*H*F.T if s else u*v.T
    C=F*Matrix([[0,1],[1,0]])*F.T if s else Matrix.zeros(4)
    B=even(A)
    T=pure(0,0,1) if s else U
    D=pure(0,0,1,-I) if s else -B.T*T.inv()*B
    E=T.row_join(B).col_join((-B.T).row_join(D))
    O=C.row_join(I*A).col_join((I*A.T).row_join(I*C))
    validate(E,O)
print('PASS: both double roots and the zero alternating-word block')
PY
```

```text
[0, I*b*d**2 - I*b*e**2, 0]
[-2*c*d*e, -I*b*d**2 + I*b*e**2, 2*a*d*e]
[2*I*a*e**2, -2*I*b*e**2, -2*I*c*e**2]
[a*c*(-1 - I), -2*I*a*d, -I*b*d*(-1 - I)]
PASS: two deformations
PASS: both double roots and the zero alternating-word block
```

## 交代階数二の両包含

Singular で Q(i) 上の二つの零点集合を検査する。最初は AᵗL が恒等となることと CLCΓ=iA の十六式、次は N の全五次小行列式を使う。各場合に元の生成元を各候補の標準基底で割る。逆に各候補のイデアルの共通部分の標準基底の各元を四回平方した余りを検査する。このため、根基性や素分解の機能に依存しない。出力は単位行列、元と共通部分の各基底の大きさ、末尾の PASS である。エラーのないことも確認する。基底の大きさは補助情報である。

```sh
Singular -q <<'SING'
ring R=(0,I),(a,b,c,d,e,f,g,h,p,q),dp;
minpoly=I^2+1;
option(redSB);
proc verify(ideal src, list pieces)
{
    ideal G=std(src);
    ideal J=1;
    int j;
    for (j=1;j<=size(pieces);j++) {
        if(size(reduce(src,std(pieces[j])))!=0){ERROR("not contained");}
        J=intersect(J,pieces[j]);
    }
    J=std(J);
    poly u;
    int k;
    for(j=1;j<=size(J);j++){
        u=J[j];
        for(k=1;k<=4;k++){u=reduce(u*u,G);}
        if(u!=0){ERROR("not nilpotent");}
    }
    print(size(G)); print(size(J));
}
matrix C[4][4]=a,b,c,d,b,e,f,g,c,f,h,p,d,g,p,q;
matrix P[4][4]=a,b,c,f,b,e,d,g,c,d,h,p,f,g,p,q;
matrix A[4][4]=1,0,0,I,0,0,1,0,0,1,0,0,-I,0,0,0;
matrix L[4][4]=0,0,0,-I,0,0,1,0,0,1,0,0,I,0,0,-1;
print(transpose(A)*L);
ideal src=ideal(C*L*P-I*A);
ideal T=q,p,g,c,b,h,e,d*f-I,a*(d-f)-2;
ideal E=q,p,g,b,c,h,d+f,a+I*f,f^2+I;
ideal H=q,p,g,b,c,e,d+f,a+I*f,f^2+I;
ideal S=p,g,2*f+I*q,2*d-I*q,c,b,4*a*q+q^2+4*I,4*e*h+q^2-4*I;
proc bad(number z){
    ideal J=2*q+z*(1+I),4*f+z*(3-I),4*d+z*(3*I-1),2*c+p,2*b+g,8*a-z*(7*I+7),2*p^2+z*(I+1)*h,4*g*p+I,2*g^2+z*(1+I)*e;
    return(J);
}
verify(src,list(T,E,H,S,bad(1),bad(-1)));
matrix N[8][8]=a,b,c,d,0,I,-1,0,b,e,f,g,1,0,0,0,c,f,h,p,I,0,0,0,d,g,p,q,0,0,0,0,0,1,I,0,I*a,I*b,I*c,I*f,I,0,0,0,I*b,I*e,I*d,I*g,-1,0,0,0,I*c,I*d,I*h,I*p,0,0,0,0,I*f,I*g,I*p,I*q;
ideal X=q,p,h,g,f,e,d;
ideal Y=q,g+I*p,f,e-h,d,b+I*c,a;
proc single(number z){
    matrix M[4][4]=0,z,I*z,0,z,0,0,0,I*z,0,0,0,0,0,0,0;
    ideal J=minor(C-M,2),d-f;
    return(J);
}
verify(minor(N,5),list(X,Y,single(1),single(-1)));
print("PASS");
SING
```

```text
1,0,0,0,
0,1,0,0,
0,0,1,0,
0,0,0,1
42
34
145
41
PASS
```

## 交代階数二の正則性と排除点

順に第二行の c=0、E と H の e=h=0、S の e=h=0 を使う。N の行空間を取り、M の二行と結合する。原稿の二次双対の次元上界、評価の三次小行列式が三次全体を張ることは法十七の非零小行列式で認証する。i=4, √2=6 はこの素体で両方の式を満たす。表示の係数、零空間の各成分はこの還元で分母が消えず、基底の階数も検査する。点対応が正次元となる直線と二つの排除点は標数零で検査する。評価の積の次数は左右とも三で足りる。

```sh
python3 - <<'PY'
from itertools import product, combinations, combinations_with_replacement
from sympy import Matrix, eye, I, sqrt, expand, kronecker_product as kron, prod, symbols
from flint import nmod_mat
pairs=list(product(range(2),repeat=2))
J=Matrix([[0,1],[I,0]])
K=J.conjugate()
Z=Matrix([[1,0],[0,0]])
A=kron(J.T,K)+kron(Z,Z)
def gamma(C):
    return Matrix([[C[2*i+b,2*j+a] for j,b in pairs] for i,a in pairs])
def relations(C):
    z=C is None
    if z:
        H=kron(J.T,Z)+kron(Z,K)
        C=Matrix([[0,0,0,0],[0,0,0,-I],[0,0,0,1],[0,-I,1,0]])
    else:
        H=A
    N=C.row_join(I*H).col_join((I*H.T).row_join(I*gamma(C)))
    if z:
        B=N.rref()[0][:4,:]
    else:
        B=eye(4).row_join(H.T.inv()*gamma(C))
    assert N.col_join(B).applyfunc(expand).rank()==4
    R=Matrix.zeros(6,16)
    for j,(m,n) in enumerate(pairs):
        R[2:,4*m+n+2]=B[:,j]
        R[2:,4*(n+2)+m]=B[:,j+4]
        R[0,4*m+n]=Z[m,n]
        R[0,4*(m+2)+n+2]=-(Z if z else K)[m,n]
        R[1,4*m+n]=J[m,n]
        R[1,4*(m+2)+n+2]=(K if z else Z)[m,n]
    return R.applyfunc(expand)
def value(t):
    x=expand(t).subs({I:4,sqrt(2):6})
    return int(x.p)*pow(int(x.q),-1,17)%17
def rank(M):
    return nmod_mat([[value(x) if x else 0 for x in row] for row in M.tolist()],17).rank()
x=symbols('x:4')
def minors(M,t):
    return [expand(M[list(j),list(k)].det(method='berkowitz'))
            for j in combinations(range(6),t) for k in combinations(range(4),t)]
def test(C):
    R=relations(C)
    L=Matrix.hstack(*R.nullspace()).T.applyfunc(expand)
    assert rank(L)==10
    for n,w in [(3,60),(4,255)]:
        assert rank(Matrix.vstack(*[kron(eye(4**j),L,eye(4**(n-2-j)))
                                   for j in range(n-1)]))==w
    for D in (kron(Matrix([x]),eye(4)),kron(eye(4),Matrix([x]))):
        M=R*D.T
        cubics=minors(M,3)
        for n in range(3,7):
            labels=[prod(t) for t in combinations_with_replacement(x,n)]
            rows=[(prod(m)*f).as_poly(*x) for f in cubics if f
                  for m in combinations_with_replacement(x,n-3)]
            if rank(Matrix([[f.coeff_monomial(t) for t in labels] for f in rows]))==len(labels):
                break
        else:
            raise AssertionError
        print(n,end=' ')
    if C is None:
        assert all(expand(f.subs({x[0]:1,x[1]:x[2],x[3]:I}))==0
                   for f in minors(R*kron(Matrix([x]),eye(4)).T,4))
    print('PASS')
test(None)
f=(1-I)/sqrt(2)
test(Matrix([[-I*f,0,0,-f],[0,0,f,0],[0,f,0,0],[-f,0,0,0]]))
q=(1+I)*sqrt(2)
test(Matrix([[-q/2,0,0,I*q/2],[0,0,-I*q/2,0],[0,-I*q/2,0,0],[I*q/2,0,0,q]]))
C=Matrix([[7*(1+I)/8,I*I/2,I/8,(1-3*I)/4],[I*I/2,I-1,(I-3)/4,1],
          [I/8,(I-3)/4,(1-I)/16,-I/4],[(1-3*I)/4,1,-I/4,-(1+I)/2]])
for sign in [1,-1]:
    t=(1-sign*I)/(2*sqrt(2))
    M=relations(sign*C)*kron(Matrix([[1,I-1,(2-2*I)*t,t]]),eye(4)).T
    assert all(w==0 for w in minors(M,3))
print('PASS: two exclusions')
PY
```

```text
3 3 PASS
3 3 PASS
3 3 PASS
PASS: two exclusions
```
