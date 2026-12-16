# 通常表示を保つときの閉路の障害

[四つの閉部分と両負の接線](../../sections/graded_cycle_obstruction.tex)と
[周期一の像の閉路](../../sections/period_one_cycle.tex)を区別する。
下では三重交叉の端点と純平方対角曲線の例外代表で、
第一切断の核への制限を両負36変数の全空間で調べる。
係数体は Q(i,√2)。一母数部分は Q(i)(a,b) で比較する。
端点のトーラスは全語の重みで検査する。二軸の交換の計算値と一巡回の計算値には
両負で負号の差がある。外部の通常成分表を使わない。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import combinations, product
from sympy import I, Matrix, diag, eye, kronecker_product, simplify, sqrt, zeros
from verify_triple_endpoint import W, G, J, D, shift, change, weight, WORDS, aligned

def alt(i,j):
    m = zeros(4)
    m[i,j], m[j,i] = 1,-1
    return m

def line(w):
    assert w == w.T
    k = Matrix.hstack(*w.nullspace())
    assert k.cols == 10
    forms = [alt(i,j) for i,j in combinations(D,2)]
    basis = [kronecker_product(x,y) for x,y in product(forms,repeat=2)]
    eq = Matrix.hstack(*[(k.T*x*k).reshape(100,1) for x in basis])
    ker = eq.nullspace()
    assert len(ker) == 1
    return sum((a*x for a,x in zip(ker[0],basis)),zeros(16))

swap = Matrix(16,16,lambda i,j:int(i==4*(j%4)+j//4))
def ratio(x,a,b,exchange=False):
    y = change(x,a,b)
    if exchange:
        y = swap*y*swap
    t = next(q/p for p,q in zip(x,y) if p)
    assert t != 0 and (y-t*x).applyfunc(simplify).is_zero_matrix
    return simplify(t)

# 端点の反対核と両負
opp = Matrix(16,16,lambda i,j:W[4*(i//4)+j//4,4*(i%4)+j%4])
assert opp.rank() == 8
for p in [Matrix([[0,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,0]]),
          Matrix([[0,0,0,I],[0,1,0,0],[0,0,1,0],[I,0,0,0]])]:
    assert (p.reshape(1,16)*opp).is_zero_matrix
m = line(W)
for x,y,z,u in WORDS:
    if m[4*x+y,4*z+u] or W[4*x+y,4*z+u]:
        assert sum(weight[j] for j in (x,y,z,u)) == 0
h = I/sqrt(2)
l0 = diag(-1,Matrix([[0,-I],[I,0]]),1)
l1 = diag(1,Matrix([[0,1],[1,0]]),1)
for a,b,ex,r in [(G,J,False,1),(l0,l1,False,-1),(shift(3),shift(3),False,1),
                 (diag(1,h,h,1),diag(I*h,I,I,I*h),True,-1)]:
    assert simplify((-1)**ex*ratio(m,a,b,ex)/ratio(W,a,b,ex)) == r
for x,y,z,u in WORDS:
    if x^y^z^u == 1:
        for j,k in product(range(2),repeat=2):
            assert simplify(aligned(x^j,y^k,z^j,u^k)/aligned(x,y,z,u)) in (1,-1)

# 純平方対角曲線。四次式の交差項の係数を順列数6で割る。
t = (1+I)/sqrt(2)
def term(word):
    x,y,z,u = sorted(word)
    if x == u:
        return 8*t*(-1)**x
    if x == y and z == u and x < 2 <= z:
        return 4*(I+(-1)**(x+z))
    return 0
n = Matrix(16,16,lambda i,j:term([i//4,i%4,j//4,j%4]))
s = eye(4)[:,[1,0,2,3]]*diag(t,-I*t,1,I)
v = line(n)
assert ratio(n,s,s) == 1 and ratio(v,s,s) == -I
assert simplify(s.det()**2) == -1
for g in [diag(-1,1,1,1),shift(1)*diag(1,1,I,I),shift(2)]:
    assert ratio(n,g,g) in (1,-1) and ratio(v,g,g) in (1,-1)
print("PASS: both alternating lines, endpoint and exceptional actions, four permutation pairs")
PY
~~~
