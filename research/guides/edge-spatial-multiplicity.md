# 純曲線の次数と重複度の差

[主原稿](../../sections/edge_spatial_multiplicity.tex)。[四辺の平面計算](edge-plane-degrees.md)に二つの例外の六行四列行列を入れる。反可換型では二平方の係数を1、混合係数を 0,1,2 とし、二重根の場合も含める。最後が Jordan 型である。順に二式の交叉長、残余イデアルの重複度、平面基点の長さを有理数上で出力する。単項式イデアルの冪も第32冪まで検算する。Python 3 と SymPy を使う。

任意の係数と全ての冪での結論には主原稿の直接証明を使う。可換型で例外曲線の上の二次初期部分が共通零点を持つ場合には、三次式を初期部分だけで割る議論では足りない。ブローアップでの単元倍と関係層の一次コホモロジーを確認する。

```python
from sympy.polys.matrices import DomainMatrix
from sympy import Matrix, Poly, QQ, gcd_list, symbols, groebner
from itertools import combinations
x=symbols('x0:4')
a,b=symbols('a b')
def run(forms,n):
    def mix(t):
        return sum(t**i*f for i,f in enumerate(forms))
    B=groebner([mix(2),mix(3)],a,b,domain=QQ,order='grevlex')
    powers=[g.LM(order=B.order).exponents for g in B.polys]
    basis=[a**i*b**j for i in range(n*n) for j in range(n*n)
           if all(i<k or j<l for k,l in powers)]
    assert len(basis)==n*n
    def col(v):
        z=Poly(B.reduce((mix(5)*v).expand())[1],a,b)
        return [z.coeff_monomial(u) for u in basis]
    A=Matrix([col(v) for v in basis])
    return A.rows,DomainMatrix.from_Matrix(A**A.rows).rank(),n*n-groebner_len(forms,n)
def groebner_len(forms,n):
    B=groebner(forms,a,b,domain=QQ,order='grevlex')
    powers=[g.LM(order=B.order).exponents for g in B.polys]
    return sum(all(i<k or j<l for k,l in powers)
               for i in range(n*n) for j in range(n*n))
def plane(M,r,length):
    F=[M[list(I),:].det().expand() for I in combinations(range(6),4)]
    f=gcd_list(F)
    assert Poly(f,*x).total_degree()==0
    G=[Poly(h,*x).exquo(Poly(f,*x)).as_expr() for h in F]
    sub=dict(zip(x,(a,b,1+2*a+3*b,1+3*a+5*b)))
    N,R,S=run([h.subs(sub) for h in G],4)
    assert (N,N-R,N-S)==(16,r,length)
    print(N,N-R,N-S)
u,v,z,w=x
for c in (0,1,2):
    plane(Matrix([[v,u,0,0],[z,0,-u,0],[0,z,-v,0],
                  [w,0,0,-u],[0,w,0,-v],[-u,-v-c*u,w,-z]]),6,5)
plane(Matrix([[v-u,-u,0,0],[z,-2*u,-u,0],[0,z-v,-v,0],
              [w,0,0,-u],[0,w,0,-v],[0,0,w,-z]]),7,6)
for k in range(1,33):
    G=[(3*i+j,3*(k-i-j)+j) for i in range(k+1) for j in range(k-i+1)]
    assert sum(min(a for a,b in G if b<=t) for t in range(3*k))==3*k*k+2*k
print('powers',k)
```

```text
16 6 5
16 6 5
16 6 5
16 7 6
powers 32
```
