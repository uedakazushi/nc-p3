# Walsh の四次中心で一方向を選ぶ

[定理と証明](../../sections/central_plane_line_test.tex)・[一始点の次元差](central-direction.md)・[既存の固定リスト](../../sections/finite_rank_recognition.tex)。
標数零の代数閉体。標準有限 Frobenius 窓で、周囲の 30節点四次三様体型内か、四辺有限で反対交換が同時対称化不能な場合に使う。後者では AS なら Walsh に入る。全17成分に一律に課す判定ではない。

* 四次中心の次元が5でなければ棄却。双対座標で平面上の四次補間15点と交わらない直線上の5点を取る。射影中心で曲面の正の倍数は豊富になり、曲線と交わるため、AS なら20点を全て無限商にできない。量子例はこの平面を保ち同じ補直線から4点を選ぶ方法の限界を示す。
* 四辺有限なら四次像は平面を含めず、直線上は二次用3点でよい。さらに元の経路の長さ8で対称積を検査すれば、核が零なら平面上15点、一次元なら二次式が消えない1点で足りる。核がそれ以上なら棄却。
* 一始点の商の次元が長さ10まで全部一致する最初の方向で、全始点のソクル認証を一度行う。不合格なら終了。ASなら選ばれた方向の認証は必ず成功する。合格の十分性は四中心切断からの全次数定理に依拠する。長さ六の中央方程式を使う別法は本文参照。

## 再現

リポジトリ直下で既存の有限辺判定の依存環境を使う。既存実装は比較のため従来のリストを維持した。
補間と有理数例の各モードを有理数上で照合する。量子例はガウス有理数体で、始点0、全終点、長さ0から19まで、四乗の値が末尾の h 個だけ零で他は1、積の値は h=0 で1、他は零とした。四乗を先に課した基底で残る乗法の階数と全層の公式を比較する。任意の非零値、零位置、始点、全次数の主張は単項式による証明による。テストの最後は PASS が出る。

~~~sh
PYTHONPATH=computations python3 -P - <<'PY'
from itertools import product,combinations_with_replacement
from math import comb
from finite_rank_recognition import I,Paths,add,ONE,sparse,sp
from verify_finite_rank_recognition import walsh_sample

def plane(d):
    return [(1,i,j,0,0) for i in range(d+1) for j in range(d+1-i)]

def line(d):
    return [(0,0,0,1,i) for i in range(d+1)]

def cut(edges,C,a):
    # On either list the first nonzero entry equals 1.
    index=next(i for i,x in enumerate(a) if x)
    assert a[index]==1
    equations=[[] for _ in I]
    for p in I:
        for j in range(5):
            if j==index: continue
            row=C[j][p].copy()
            add(row,C[index][p],-a[j])
            equations[p].append(row)
    return Paths(edges,equations)

def extend(P,p,n):
    old=P.bases[p][n-1]
    from finite_rank_recognition import reduction
    free,images=reduction(P.equations(p,n),4*len(old))
    P.bases[p].append([old[k//4]+(k%4,) for k in free])
    P.steps[p].append(images)
    return len(free)

def quadratic(P,C):
    p=0
    for n in range(6,9):
        if extend(P,p,n)!=comb(n+3,3): return False
    rows=[]
    pairs=list(combinations_with_replacement(range(5),2))
    for i,j in pairs:
        row={}
        for v,x in C[i][p].items():
            for w,y in C[j][p].items():
                add(row,P.image(p,v+w),x*y)
        rows.append([row.get(k,0) for k in range(165)])
    kernel=sp.Matrix(rows).T.nullspace()
    if not kernel: return plane(4)
    if len(kernel)!=1: return False
    for i,j in pairs:
        a=tuple(int(k in (i,j)) for k in range(5))
        if sum(a[u]*a[v]*x for (u,v),x in zip(pairs,kernel[0])):
            return [a]
    raise AssertionError('nonzero quadric')

def certify(edges,mode):
    # Only call after checking the hypotheses of the theorem.
    P=Paths(edges)
    if not all(P.check(n,comb(n+3,3)) for n in range(1,6)): return False
    C=P.center()
    if C is None: return False
    if mode=='all': probes=plane(4)+line(4)
    elif mode=='finite': probes=plane(4)+line(2)
    else:
        assert mode=='adaptive'
        probes=quadratic(P,C)
    if not probes: return False
    h=[sum(sum(a)==n for a in product(I,repeat=4)) for n in range(13)]
    for a in probes:
        D=cut(edges,C,a)
        if not all(extend(D,0,n)==h[n] for n in range(1,11)): continue
        print(mode,len(probes),a,flush=True)
        return (all(extend(D,p,n)==h[n] for p in I
                    for n in range(len(D.bases[p]),13)) and D.top_socle(12))
    return False

for d in (2,4):
    pts=plane(d)+line(d)
    assert len(pts)=={2:9,4:20}[d]
    M=sp.Matrix([[sp.prod(a[i] for i in mon) for mon in
                  combinations_with_replacement(range(5),d)] for a in pts])
    assert M.rank()==len(pts)
assert len(plane(4)+line(2))==18

# Direct computation in the quantum window.
# The exponent matrix records powers of i in X_j X_k = q_jk X_k X_j.
q=sp.Matrix([[0,0,0,-1],[0,0,-1,0],[0,1,0,2],[1,0,-2,0]])
assert q.T==-q and all(x%4==3 for x in q*sp.ones(4,1))
assert sum(q[i,j] for i in I for j in I if i<j)==0
for h in range(4):
    t=[int(j<4-h) for j in I]
    z=int(h==0)
    f=[16,16,28,37][h]
    for j in I:
        S=[a for a in product(I,repeat=4) if sum(a)%4==j]
        if h==0:
            reps=[a for a in S if (sum(a),a)==min((sum(b),b) for b in
                  (tuple((u+k)%4 for u in a) for k in I))]
        else:
            reps=[a for a in S if any(not t[i] and not a[i] for i in I)]
        assert len(reps)==f
        for n in range(j,20,4):
            source=[a for a in S if sum(a)<=n-4]
            target=[a for a in S if sum(a)<=n]
            M=sp.zeros(len(target),len(source))
            for c,a in enumerate(source):
                M[target.index(a),c]-=z
                b=tuple((x+1)%4 for x in a)
                phase=sum(q[i,k]*a[k] for i in I for k in range(i))
                M[target.index(b),c]+=sp.I**phase*sp.prod(t[i] for i in I if a[i]==3)
            # Complement uses residue -j. At z nonzero all diagonal orbits
            # have one surviving basis vector.
            opposite=[a for a in product(I,repeat=4) if (sum(a)+j)%4==0 and sum(a)<=12-n]
            if h==0:
                r=len({tuple((x-a[0])%4 for x in a) for a in opposite})
            else:
                r=sum(any(not t[i] and not a[i] for i in I) for a in opposite)
            assert len(target)-M.rank()==sum(sum(a)==n for a in S)+f-r
    print('quantum',h,f,flush=True)
w=walsh_sample()
edges=[]
for _ in I:
    edges.append([sparse(c) for c in w.columnspace()])
    w=sp.Matrix(16,16,[w[64*(i%4)+i//4] for i in range(256)])
from finite_rank_recognition import finite_window,axis,overlap_dimension
assert finite_window(edges) and overlap_dimension(edges,0)==4
assert axis(w,0) is None or axis(w,1) is None
for mode in ['finite','adaptive','all']:
    assert certify(edges,mode)
print('PASS: central plane and line')
PY
~~~
