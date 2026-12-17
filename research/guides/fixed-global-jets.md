# 全次元での二次判定

[主原稿](../../sections/fixed_global_jets.tex)。[有限固定部分](fixed-spatial-class.md)と[一点検査](fixed-point-jets.md)を正次元の固定部分へ延長する。第三条件の存在判定と全称判定を両方使う。各点で比較する行列は一次・二次の九単項式を行とし、三本の代入結果、さらに四歩の差三本に対して、それぞれ 1 と三変数を掛けたものを列に取る。

Python 3 と SymPy で量子型を独立変数のまま検算し、特異型の三行を有理数上で全て処理する。(K) の頂点では高さ z=1 で第一辺の残りは二次までで t² のみ、四歩の差は下の三式となる。階数三の証明には定数小行列式を使う。最後は重複直線で横断係数も使った後の線型系である。

```python
import sympy as s
x,y,z,Q,a,b,t=s.symbols('x y z Q a b t')
u=s.Matrix([x,y,z])
M=s.Matrix([[-a*x,-Q*z,y],[z,-b*y,-Q*x],[-Q*y,x,0]])
assert s.expand(M.det()-((1-Q**3)*x*y*z-Q*a*x**3-Q*b*y**3))==0
assert M.subs({x:0,y:0,z:1})[:2,:2].det()==Q
print('quantum determinant and transverse minor',M.det(),Q)
K=s.Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
for i,(f,w) in enumerate([(x**3/3+y*y*z,(1,0,3)),(x*x*z+x*y*y,(0,1,2)),((x**3+y**3)/3,(0,0,1))]):
    assert s.expand(f.subs({v:t**h*v for v,h in zip(u,w)})-t**(sum(w)-1)*f)==0
    H=s.hessian(f,u)
    M=H/2+K
    minors=[s.factor(M.minor(j,j)) for j in range(3)]
    assert s.groebner(minors,x,y,z).is_zero_dimensional
    assert M.det()!=0 and ((H.det()!=0)==(i<2))
    F=M.subs(z,1)
    A=F[:2,:2]
    J=s.simplify((-A.inv()*F[:2,2]).jacobian([x,y]).subs({x:0,y:0}))
    assert J==[s.Matrix([[1,-2],[0,1]]),s.Matrix([[1,0],[2,1]]),s.eye(2)][i]
    assert (J**4!=s.eye(2))==(i<2)
    print(i,s.factor(M.det()),minors,'fourth power',J**4)
    if i==2:
        p=s.Matrix([x-y**2,y+x**2,1])
        assert all(s.rem(v.subs({x:x*t,y:y*t}),t**3,t)==0 for v in F*p)
# Two local tests over Q(a), and a basis test for a double line
mon=(x,y,t,x*x,x*y,x*t,y*y,y*t,t*t)
def rows(forms):
    return s.Matrix([[s.Poly(f*g,x,y,t).coeff_monomial(m) for f in forms
                      for g in (1,x,y,t)] for m in mon])
R=rows([t*t,0,0])
C=rows([t*t,0,0,4*(a*t*x-y*y),4*(x*x-a*t*y),0])
assert R.shape==(9,12) and C.shape==(9,24)
assert R.rank()==1 and C.rank()==3 and abs(C.extract([8,6,3],[0,12,16]).det())==16
print('K at its vertex',R.shape,C.shape,'ranks 1 and 3')
M=s.Matrix(3,3,s.symbols('m:9'))
h=4*M.T+(M-M.T)
assert s.Matrix(list(h)).jacobian(list(M)).rank()==9
print('plane test including the transverse coefficient, rank 9')
```

```text
quantum determinant and transverse minor -Q**3*x*y*z - Q*a*x**3 - Q*b*y**3 + x*y*z Q
0 x**3 - x*y**2 + 3*y**2*z [(x - y)*(x + y), y**2, z*(x + z)] fourth power Matrix([[1, -8], [0, 1]])
1 -x*(x**2 - 3*x*z - 3*y**2) [x**2, -(x - y)*(x + y), x*z - y**2 + z**2] fourth power Matrix([[1, 0], [8, 1]])
2 (x + y)*(x**2 - x*y + y**2) [x**2, y**2, x*y + z**2] fourth power Matrix([[1, 0], [0, 1]])
K at its vertex (9, 12) (9, 24) ranks 1 and 3
plane test including the transverse coefficient, rank 9
```
