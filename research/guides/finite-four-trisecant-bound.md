# 四本の三割線と六つの単純印

[主原稿](../../sections/finite_four_trisecant_bound.tex)。[二印の三角形の重なり](../../sections/finite_two_mark_overlap.tex)の (3)–(5) と [四位置の和](../../sections/finite_two_mark_four_lines.tex)の (13) を使う。

## 有限被覆への適用

未知の一般有限非対称成分において、行列式比が1と異なる組なら thm:two-mark-four-trisecants を使う。全て1なら thm:two-mark-only-triangles と lem:two-mark-overlap-neighbors、lem:two-mark-overlap-opposite を経由する。隣接する第三印の相異は thm:two-mark-cross-ext、反対の相異は thm:opposite-scroll-trisecant による。どちらも幾何学的一般点で四本が得られた後に今回の上界と射影次元75以上を比較する。特殊点で四本の存在を仮定できるとは限らない。軸を持つ一般点の排除は cor:finite-generic-axis の別の論証による。有限部分の二成分への所属から個々のAS性を推論しない。全次数への十分性は cor:bar-forty-nine-determinant 等の判定を別に使う。

## 検算

Python 3 と SymPy で有理数上の恒等式を検査する。三段目の入力は computations/verify_two_mark_overlap.py と同じ四交換子である。対角の場合、解いた二十変数の主元、八列の消去で逆にする小行列式、各枝で用いる小行列式は全て非零定数倍の Laurent 単項式である。主元の非消滅を変数の非零性の下で検査し、最高次部の長さを三次単項式までの剰余で確認する。

```python
"""Symbolic pivots of the four odd equations for both overlap charts."""

from itertools import product
from sympy import Matrix, eye, symbols


def verify():
    # Divide the four commutators by their eigenvalue differences.
    # All off-diagonal block multipliers can be taken independently nonzero.
    s, t, a, b, c, d, e, f, g, h = symbols("s t a b c d e f g h", nonzero=True)
    u, v = eye(2).columnspace()
    A, B, C, D = u*(u.T+s*v.T), v*v.T, u*u.T, v*(v.T+t*u.T)
    j, l = a*u*(v.T+t*u.T), b*(u+s*v)*u.T
    G, F = c*u*v.T, d*A
    m, k = e*u*v.T, f*v*v.T
    i, H = g*u*(v.T+t*u.T), h*v*v.T
    blocks = {name: [Matrix(2, 2, lambda r, q: symbols(f"{name}{idx}{r+1}{q+1}"))
                     for idx in (1, 2)] for name in "XYZT"}
    X, Y, Z, T = blocks.values()
    equations = {}
    for x, y, z in product(range(2), repeat=3):
        triple = f"{x+1}{y+1}{z+1}"
        equations[1, triple] = ((A*Z[y]-Z[y]*A)[x,z] + (j*T[z])[x,y] - (l*Y[x])[z,y])
        equations[2, triple] = ((C*T[z]-T[z]*C)[x,y] + (G*Z[y])[x,z] - (F*X[x])[y,z])
        equations[3, triple] = ((X[x]*B-B*X[x])[y,z] + (Y[y]*m)[x,z] - (T[z]*k)[x,y])
        equations[4, triple] = ((Y[y]*D-D*Y[y])[x,z] + (X[x]*i)[y,z] - (Z[z]*H)[y,x])
    from sympy import factor,cancel
    vs=[v for pair in blocks.values() for mat in pair for v in mat]
    geom={a:1/(d*e*h),b:1/(c*f*g),s:0,t:0}
    var=[v for v in vs if v not in [mat[1,1] for mat in X+Y]+[mat[0,0] for mat in Z+T]+[mat[i,1-i] for mat in X for i in (0,1)]]
    M=Matrix(list(equations.values())).xreplace(geom)
    sol={}
    for _ in range(7):
        for y1 in M:
            r=cancel(y1.xreplace(sol))
            rem=set(var)&r.free_symbols
            if len(rem)==1:
                z1,=rem
                assert factor(r.diff(z1)).is_nonzero
                sol[z1]=cancel(z1-r/r.diff(z1))
    assert len(sol)==len(var)==20
    assert all(cancel(y)==0 for y in M.xreplace(sol))
    C0=lambda X,Z:X*Z-Z*X
    free=[mat[1,1] for mat in X+Y]+[mat[0,0] for mat in Z+T]
    qu=[(C0(X[x],Z[z])[y,t]+C0(Y[y],T[t])[x,z]).xreplace(sol) for x,y,z,t in product(range(2),repeat=4)]
    J=Matrix(qu).jacobian(free)
    A0,B0,C1,D0=symbols("X112 X121 X212 X221")
    v,w=symbols("v w",nonzero=True)
    pairs=[([1,4],[0,4]),([11,14],[1,5]),([2,8],[2,6]),([7,13],[3,7])]
    for rows,cols in pairs:
        assert J[rows,sorted(set(range(8))-set(cols))].is_zero_matrix
        ratio=factor(J[rows,cols].det()/(A0*D0-B0*C1))
        print(ratio)
        assert ratio.is_nonzero and not ratio.has(A0,B0,C1,D0)
    for l in [(1,v,w,v*w),(0,0,1,v),(1,v,0,0)]:
        M=J.subs(dict(zip([A0,B0,C1,D0],l)))
        ix=[1,11,2,13 if l[0] else 7]
        N=M[ix,:]
        pc=([0,1,2,3] if l[2] and l[0] else [0,5,6,3] if l[2] else [4,1,2,7])
        pivot=N[:,pc]
        assert factor(pivot.det()).is_nonzero
        fc=sorted(set(range(8))-set(pc))
        L=M[[3,6,9,12],:]
        H=(L[:,fc]-L[:,pc]*pivot.inv()*N[:,fc]).applyfunc(factor)
        if w in l:
            assert H[0,1]==-1
            assert cancel(v*H[0,2]+H[1,2]-g*v*(1-c**2*f*g*v*w**2/(d*e*h**2)))==0
            assert cancel(v*H[0,1]+H[1,1])==0
        else:
            assert factor(H[[0,3],[0,1]].det()).is_nonzero
    print("PASS: 20 pivots, 32 identities and four pairs")
verify()
from sympy import groebner
from itertools import combinations_with_replacement
a,b,u=symbols("a b u")
v=-a-b-u
G=groebner([a*b,u*v,a*u,b*v,a*v+b*u],a,b,u,order="grevlex")
assert all(G.reduce(i*j*k)[1]==0 for i,j,k in combinations_with_replacement((a,b,u),3))
assert G.reduce(b*u)[1]!=0
assert all(G.reduce(q)[1]==0 for q in (a*a-b*u,b*b+b*u,u*u+b*u))
print("PASS: length 5")
```

```text
1/(e*h)
-1/(c*f)
1/(e*f)
-d*g
PASS: 20 pivots, 32 identities and four pairs
PASS: length 5
```
