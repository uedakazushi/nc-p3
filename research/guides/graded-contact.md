# 反転・Walshの共通境界

[全点の証明](../../sections/graded_contact_test.tex)の記号と
[二歩の行列式](../../sections/graded_cycle_obstruction.tex)を用いる。
通常関係空間で反転のみ、Walshのみの側からそれぞれ閉包を取る。
交叉上の通常表示は、反対曲線の作用が向きを逆にし、最高倍率の平方を
軸同定後の二歩の行列式で割った値が −1 の場合に限り両閉包に属する。
通常側の三つの共通境界を四枠で飽和すると二つの閉集合になる。
有限安定群と[有限位数の極限](../../sections/finite_shift_limits.tex)から全て安定である。
全通常逆像は本文末の分岐値・節点値を用いる有限判定で求める。

## 四行六例での独立な線型計算

リポジトリ直下で SymPy を使う。係数は Q(i) で、浮動小数点は使わない。
辺 j の座標 z は次の節点へ向かい、交換は逆向きの辺へ k[j]/z で移す。
二乗の倍率は r[j]。最後の節点の貼合せ gl は積 ∏ k[j]^m[j] / gl² = −1
となるように選ぶ。第一束の四切断とその引戻しを掛け、各辺の全係数を積み重ねた
行列 P を作る。S は交換、T はその二乗である。
各固有値から一本ずつ選ぶ段階での b の有限探索は例を得るためだけに使う。
各辺での最大公約数と最高係数で無基点を検査する。
鉛筆を除いた積の核 K に対して混合交代形式の制限 A を計算し、
余核双対の交代行列 h への作用も直接比較する。
最後の三列は最高倍率の平方と同じ固有値を持つ混合空間の次元、
その中の制限核の次元、残りの制限核の次元。
中央の列は枠の差だけで尽きる。従って法線での T は負で、
半回転を含めると正になる。全パラメーターでの必要十分性は本文の証明による。

~~~sh
python3 -P - <<'PY'
from itertools import combinations, product
from sympy import I, Matrix, diag, eye, kronecker_product as kron, zeros, prod, Poly
from sympy.abc import z

def skew(i,j):
    m=zeros(4)
    m[i,j],m[j,i]=1,-1
    return m

def verify(deg, signs, eta):
    n=len(deg)
    rev=lambda j: (-1-j)%n
    r=[signs[(j+1)%n]//signs[j] if m==1 else (1 if j==rev(j) else -1) for j,m in enumerate(deg)]
    k=[r[j] if j>rev(j) else 1 for j in range(n)]
    assert all(k[rev(j)]==r[j]*k[j] for j in range(n))
    gl=I if prod(k[j]**m for j,m in enumerate(deg))==1 else 1
    # Sections of L, and s*L in the corresponding basis
    rows=[]
    weights=list(signs)
    for j,m in enumerate(deg):
        B=eye(4)
        row=B[:,j]+z**m*(gl if j==n-1 else 1)*B[:,(j+1)%n]
        if m==2:
            row+=z*B[:,len(weights)]
            weights.append(r[j]*signs[j])
        rows.append(row)
    t=diag(*weights)
    def polynomials(col):
        start=0
        for m in deg:
            yield sum(col[start+i]*z**i for i in range(2*m+1))
            start+=2*m+1
    values=[kron(row,z**deg[j]*rows[rev(j)].subs(z,k[j]/z))
            for j,row in enumerate(rows)]
    P=Matrix.hstack(*(Matrix([x[i].expand().coeff(z,l) for x,m in zip(values,deg)
                              for l in range(2*m+1)]) for i in range(16)))
    assert P.rank()==8
    swap=Matrix(16,16,lambda i,j:int(i==4*(j%4)+j//4))
    S=kron(t,eye(4))*swap
    T=kron(t,t)
    assert S*S==T
    null=Matrix.hstack(*P.nullspace())
    assert (P*S*null).is_zero_matrix
    F=[]
    for u,expected in [(1,3),(eta,2 if eta!= -1 else 3)]:
        Q=sum((u**(4-j)*S**j for j in range(4)),zeros(16))
        basis=(P*Q).columnspace()
        assert len(basis)==expected
        F.append(Matrix.hstack(*basis))
    for b in range(1,12):
        pair=[v*Matrix([1,b+2,b*b+1][:v.cols]) for v in F]
        terms=[list(polynomials(v)) for v in pair]
        if all(Poly(p,z,extension=I).gcd(Poly(q,z,extension=I)).degree()==0
               and max(Poly(p,z).degree(),Poly(q,z).degree())==2*m
               for m,p,q in zip(deg,*terms)):
            break
    else:
        raise AssertionError
    K=Matrix.hstack(*(v[:16,:] for v in P.row_join(Matrix.hstack(*pair)).nullspace()))
    assert K.cols==10
    piv=K.T.rref()[1]
    TK=K[piv,:].inv()*(T*K)[piv,:]
    assert T*K==K*TK
    sym=[eye(4)[:,i]*eye(4)[:,i].T for i in range(4)]
    sym.extend(skew(a,b).applyfunc(abs) for a,b in combinations(range(4),2))
    mats=[kron(v,skew(a,b)) for v in sym for a,b in combinations(range(4),2)]
    A=Matrix.hstack(*[(K.T*x*K).reshape(100,1) for x in mats])
    assert A.rank()==44
    ix=[10*i+j for i,j in combinations(range(10),2)]
    vv=A[ix,:].T.nullspace()[0]
    h=zeros(10)
    for (i,j),v in zip(combinations(range(10),2),vv):
        h[i,j],h[j,i]=v,-v
    assert TK*h*TK.T==t.det()*h
    plus=[j for j,x in enumerate(mats) if T*x*T==eta**2*x]
    dim=len(plus)-A[:,plus].rank()
    orbit=sum(a==b for a,b in product(weights,repeat=2))-1
    assert dim==orbit
    assert t.det()**(-60)*TK.det()**9/t.det()*eta**32==-1
    print(deg,signs,eta,len(plus),dim,16-dim)
for eta in [I,-I]:
    verify([2,2],[1,1],eta)
    verify([1]*4,[1,-1,1,-1],eta)
verify([1,2,1],[-1,1,1],-1)
verify([1]*4,[-1,1,1,1],-1)
PY
~~~

期待値は第一型の四例で 32 7 9、第二型の二例で 30 9 7。全例で rank P = 8、rank A = 44。
