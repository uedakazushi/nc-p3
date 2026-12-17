# 固定長五の二切断

[主原稿](../../sections/fixed_five_trace.tex)。最初に全次元の七母数表示を使い、二印交換で不変な正規化と、中心文字 b の直線を取る。跡零行列が零なら印は射影直線全体、行列式だけが零なら固有直線は一つ。台の合流には b 自体が固有ベクトルになる条件を使う。

Python 3 と SymPy の検算は有理関数体での交換、外積、分岐、跡対合と、有理数上の三局所環の乗法表。最後の三行は局所長、接次元、極大イデアルの二乗の次元、ソクル次元。第一型には別に孤立単純点がある。因子の降下と滑らかさは本文の証明による。

```python
from sympy import Matrix, eye, symbols, zeros, cancel, factor
a,g,b,e,h,d,r = symbols("a g b e h d r")
L = Matrix([[a,0],[g,0]])
def normalize(M):
    return (M-eye(2)*M.trace()/2)/(1-2*M.trace())
A = normalize(L)
assert (A-normalize((L-a*eye(2))/(1-4*a))).applyfunc(cancel)==zeros(2)
v = Matrix([b,e])
assert cancel((1-2*a)*v.row_join(A*v).det()-b*(b*g-a*e))==0
print(factor(-A.det()),-Matrix([[h,d],[r,-h]]).det(),Matrix([[5,r],[r,r*r]]).det())
# local bases 1,u,v,v^2 ; 1,u,v,u^2,v^2 ; 1,u,v,w,u^2
for n,s,products in [(4,2,{(2,2):3}),(5,2,{(1,1):3,(2,2):4}),
                     (5,3,{(1,1):4,(2,2):4})]:
    ops=[]
    for i in range(1,s+1):
        M=zeros(n)
        M[i,0]=1
        for (j,k),z in products.items():
            if i==j: M[z,k]=1
        ops.append(M)
    assert all(M*N==N*M and all(M*N*P==zeros(n) for P in ops)
               for M in ops for N in ops)
    print(n,s,Matrix.hstack(*(M*N for M in ops for N in ops)).rank(),
          n-Matrix.vstack(*ops).rank())
```

```text
a**2/(4*(2*a - 1)**2) d*r + h**2 4*r**2
4 2 1 2
5 2 2 2
5 3 1 2
```
