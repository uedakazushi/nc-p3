# 一組の二重消滅と有限成分の別証

[主原稿](../../sections/finite_adjacent_proportional_limit.tex)。[右上成分を自由にした四乗式](finite-adjacent-pencil-extension.md)から、固有直線と行列を同時に動かして得る。合流で生じる極と零点を約分した後に重根へ特殊化する。二重消滅までの証明は従来のものを使い、以後は三割線の強制を経ずに次元上界を使う。

以下は重根、右上の零値、階数1交換子を含む四入力での補助検算で、一般の証明は主原稿にある。リポジトリ直下で Python 3 と SymPy を使い、一時ファイルへ保存して `PYTHONPATH=computations python3 -P ファイル名` で実行する。[三段目の組立](../../computations/verify_two_mark_one_line.py)で二段目も検査する。出力は行列式比、右上、左下、式の両辺の比の順。

```python
from sympy import *
from verify_two_mark_one_line import odd_matrix
for d,a,x in [(5,1,5),(5,0,3),(5,1,16),(1,2,5)]:
    d,a,x=map(Integer,(d,a,x));q=d-1
    J=Matrix([[1,a],[0,d]])
    H=Matrix([[d,0],[x,1]])
    if q:
        C=Matrix([[2*d+(a*3-x*(1+2*a))/q,1],[3,2]])
    else:
        C=Matrix([[3,1],[x*(1+2*a)/a,2]])
    Z=Matrix(2,2,symbols('b:4'))
    rows=Matrix(list(J*C*Z-H*Z*C)).jacobian(list(Z))
    P,Q=[p.reshape(2,2) for p in rows.nullspace()]
    D=P+7*Q
    assert C.det()*D.det()!=0 and J*C*D==H*D*C
    A=B=Matrix([[3,1],[2,1]])
    F=Matrix([[1,1],[0,d]])
    S=F*A*B;R=J*C*D
    z,w=2,7
    mu=a+q*z
    u=Matrix([[-mu,z],[0,-1]])
    v=Matrix([[0,1],[0,q]])
    r=Matrix([[-1,-q],[w,-x]])
    s=Matrix([[0,0],[1,0]])
    g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
    h=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
    M=odd_matrix(A,B,C,D,R,S,g,h,i,j,k,l,f,m)
    nu=(A[0,0]+q*A[0,1]-A[1,1])/A[1,0]
    LC=w*(C[0,1]+a*C[1,1])-C[0,0]+d*C[1,1]+(d*mu*nu-a-d*z)*C[1,0]
    LD=w*D[0,1]-d*D[0,0]+D[1,1]+(mu*nu-z+a)/d*(D[1,0]+x*D[0,0])
    rhs=(A*B*C*D).det()**2*(A[1,0]*B[1,0]*LC*LD)**4/d**2
    print(d,a,x,M.det(method='domain-ge')/rhs)
    assert rhs and M.det(method='domain-ge')==rhs
```

```text
5 1 5 1
5 0 3 1
5 1 16 1
1 2 5 1
```
