# 有理 I 点の平滑化と自由点対の枠

[主原稿](../../sections/hesse_image_component.tex)の thm:i-negative-two-point-smoothing と
cor:i-free-pair-frame-open の計算を再生する。対象は九・十反復曲線の有理点とその共役。
通常像の検算で I の有限性に使った一般の代数的選択点とは別である。
固定 as4 の通常成分への包含と全次数正則性の入力は [台帳](../BASELINE.md) による。
この二点の計算だけで成分上の全点について滑らかさや中心の持上げを主張しない。

[原始四乗根の検算](as4-primitive-replay.md)で固定ファイルを読み出し、
同じ tmp と PYTHONPATH を使う。追加の外部二本は large_bases と
その import 先である。検証記録の as4_primitive_replay の全 Python blob を照合する。
NumPy 2.3.5 を併用した。次のコードは同じシェル内で順に実行する。

## 有理点

固定コードを最後まで実行し、classified_point への引数のうち長さ18の行を選ぶ。
外積の核から復元した交代行列の六平面が当該の関係六平面と一致することも検査する。
入力の係数や関係はファイルに出力しない。

```bash
cat >"$tmp/point.py" <<'PYTHON'
import sys
from itertools import combinations
import sympy as sp
import verify_moduli_quarter_large_bases as L
assert __debug__
rows=[]
def get(frame,event,arg):
    if event=="call" and frame.f_code==L.classified_point.__code__:
        env=frame.f_locals
        rows.append((env["quadrics"],env["parameters"]))
sys.setprofile(get)
try:L.main()
finally:sys.setprofile(None)
(q,t),=[item for item in rows if len(item[1])==18]
f=L.columns(q+[sp.I*L.bracket(x,y) for x,y in combinations(L.letters,2)])
w,k,_=L.wedge_kernel(f)
v=(w*k*sp.Matrix(t)).applyfunc(sp.expand)
assert v.shape==(256,1) and k.cols==18
M=v.reshape(16,16)
assert M==-M.T and M.rank()==6
assert M.row_join(L.classified_point(q,t)).rank()==6
data=dict(tensor=list(map(str,v)))
print("PASS rational I, common six-plane",flush=True)
PYTHON
```

## 標数零での検算

二つの切断から交代行列の接条件を作る。各座標点で左右のJacobi核を取り、
自由座標に関する二次残差を同時に打ち消す接ベクトルを四定数項の線型系から選ぶ。
四重点では定数項零を課す。自由変数への整数の代入は一つの証人の選択であり、
これとは別に全四十方向で変形写像を計算する。
二重点では二次補正に自由方向を加え、三次残差が消去可能なことを確認する。
二つの射影でそれぞれ極限点と一次方向が枠をなし、係数38個の枠を与える。
Pfaffian の代わりに六次行列式を計算し、一次行列からの補正の次数を検査する。
符号反転には有理数体上の共役を使う。最終段で一点ずつの変形写像を
五変数消去の左核の漸化式で構成し、全軌道方向の消滅を照合する。

```bash
cp "$tmp/point.py" "$tmp/checkjet.py"
cat >>"$tmp/checkjet.py" <<'PYTHON'
from itertools import product
F=sp.QQ_I
I4=range(4)
W=list(product(I4,repeat=4))
def exact(A):
    return A.applyfunc(sp.expand).to_DM().convert_to(F)
def rr(A):
    B,piv=exact(A).rref()
    return B.to_Matrix(),piv
def kernel(A):
    return exact(A).nullspace(divide_last=True).to_Matrix().T
def rot(w):
    return sp.Matrix(16,16,lambda j,l:w[(l%4)*64+j*4+l//4])
N=rot(v)
assert N==-N.T and exact(N).rank()==6
# Substitute skew coordinates and form the two induced exterior-square equations.
pairs=list(combinations(range(16),2))
A=sp.zeros(90,120)
for side,C in enumerate([M,N]):
    K=kernel(C)
    for h,(i,j) in enumerate(combinations(range(10),2)):
        def at(m):
            return m if side==0 else (m%64)*4+m//64
        def val(m):
            r,s=divmod(at(m),16)
            return K[r,i]*K[s,j]
        for b,(r,s) in enumerate(pairs):
            A[45*side+h,b]=sp.expand(val(r*16+s)-val(s*16+r))
U=kernel(A)
assert U.shape==(120,40)
print("PASS exterior tangent 40",flush=True)
def outer(x,y):
    return sp.kronecker_product(x,y)
ids=rr(M.T)[1]
R=M[list(ids),:]
mods=[]
K0=sp.zeros(4,120)
B=sp.zeros(4,1)
for c in I4:
    e=sp.eye(4)[:,c]
    line=[j for j in I4 if j!=c]
    V=sp.eye(4)[:,line]
    J=R*outer(V,e).row_join(outer(e,V))
    r=kernel(J)
    s=kernel(J.T)
    assert r.shape==s.shape==(6,1)
    h=next(j for j in range(6) if r[j])
    r=(r/r[h]).applyfunc(sp.cancel)
    x,y=V*r[:3,:],V*r[3:,:]
    a=sp.expand((s.T*R*outer(x,y))[0])
    assert (a!=0)==(c<2)
    for j,pid in enumerate(ids):
        if pid!=5*c:
            b=pairs.index(tuple(sorted((pid,5*c))))
            K0[c,b]=(1 if pid<5*c else -1)*s[j]
    B[c]=-a
    mods.append((e,V,J,r,s,h,x,y,a))
D=(K0*U).applyfunc(sp.expand)
E,piv=rr(D.row_join(B))
assert len(piv)==4 and max(piv)<40
print("PASS local constant rank 4",flush=True)
Y=sp.Matrix([((j+2)**3%23)-11 for j in range(40)])
for j in piv:Y[j]=0
b=E[:,40]-E[:,:40]*Y
for j,m in enumerate(piv):Y[m]=b[j]
u=(U*Y).applyfunc(sp.expand)
assert (K0*u-B).applyfunc(sp.expand).is_zero_matrix
H=sp.zeros(16)
for j,(r,t) in enumerate(pairs):
    H[r,t],H[t,r]=u[j],-u[j]
dR=H[list(ids),:]
for C,G in ((M,H),(N,rot(H))):
    K=kernel(C)
    assert (K.T*G*K).applyfunc(sp.expand).is_zero_matrix
pts=[]
for e,V,J,r,s,h,x,y,a in mods[:2]:
    f=R*outer(x,y)+dR*outer(e,e)
    g=sp.eye(6)[h,:]
    L,piv=rr(J.col_join(g).row_join((-f).col_join(sp.zeros(1,1))))
    assert piv==tuple(range(6))
    z=L[:6,6]
    def cub(z):
        return (R*(outer(x,V*z[3:,:])+outer(V*z[:3,:],y))
                +dR*(outer(x,e)+outer(e,y)))
    z=(z-r*(s.T*cub(z))[0]/(2*a)).applyfunc(sp.cancel)
    assert (J*z+f).applyfunc(sp.expand).is_zero_matrix
    assert sp.expand((s.T*cub(z))[0])==0
    for t in (1,-1):
        pts.append(([e,t*x,V*z[:3,:]],[e,t*y,V*z[3:,:]]))
for j in (0,1):
    assert sp.expand(sp.Matrix.hstack(*(p[j][l] for p,l in zip(pts,(0,1,0,1)))).det())
XY=[sp.Matrix.hstack(*(p[0][j] for p in pts)) for j in range(3)]
YZ=[sp.Matrix.hstack(*(p[1][j] for p in pts)) for j in range(3)]
P=[sum((outer(XY[j],YZ[n-j]) for j in range(n+1)),sp.zeros(16)) for n in range(3)]
def dm(Q):
    return exact(Q).to_sparse()
def layer(n):
    B=sum((dm(P[j]).transpose()*dm(M)*dm(P[n-j]) for j in range(n+1)),dm(sp.zeros(16)))
    if n==2:B=B+dm(P[0]).transpose()*dm(H)*dm(P[0])
    return B.to_Matrix()
G=[layer(j) for j in range(3)]
assert G[0].is_zero_matrix
def off(r,t):
    x,y=divmod(r,4)
    z,w=divmod(t,4)
    return x==y or z==w or z==(y^1) or x==(w^1)
for g in G:
    assert g==-g.T and all(g[r,t]==0 for r,t in pairs if off(r,t))
reps=[(r,t) for r,t in pairs if not off(r,t)]
assert len(reps)==38
def coeff(j,k):
    return G[k][reps[j]]
assert all(coeff(j,1) for j in [32,7,28,9,37])
assert coeff(4,2) and coeff(11,2) and not coeff(11,1)
assert sp.expand(coeff(7,1)*coeff(28,1)-coeff(11,1)*coeff(16,1))
idx=[1,2,3,6,8,12]
# The determinant of the six rows has leading order eight iff the Pfaffian has order four.
t=sp.Symbol('t')
det=(G[1].extract(idx,idx)+t*G[2].extract(idx,idx)).det(method='domain-ge')
assert sp.Poly(det,t).terms()[-1][0]==(2,)
print("PASS exact jet, free frames, determinant 8, delta 2 over Q(i)",flush=True)
blocks=[]
for c,(e,V,J,r,s,h,x,y,a) in enumerate(mods):
    m=2 if c<2 else 4
    cols=[j for j in range(6) if j!=h]
    rows=rr(J.T)[1]
    L=sp.eye(6)[list(rows),:]
    F0=(J.extract(rows,cols).inv()*L).applyfunc(sp.expand)
    X=[e,x]
    Y0=[e,y]
    for n in range(2,m+1):
        f=R*sum((outer(X[j],Y0[n-j]) for j in range(1,n)),sp.zeros(16,1))
        assert (sp.expand((s.T*f)[0])!=0)==(n==m)
        z=(-sp.eye(6)[:,cols]*F0*f).applyfunc(sp.expand)
        X.append(V*z[:3,:])
        Y0.append(V*z[3:,:])
    dual=[s.T]
    Z=[]
    block=[]
    Jseries=[]
    for n in range(m-1):
        jn=R*outer(V,Y0[n]).row_join(outer(X[n],V))
        Jseries.append(jn[:,cols])
        if n:
            rhs=sum((dual[n-i]*Jseries[i] for i in range(1,n+1)),sp.zeros(1,5))
            dual.append((-rhs*F0).applyfunc(sp.expand))
        check=sum((dual[n-i]*Jseries[i] for i in range(n+1)),sp.zeros(1,5))
        assert check.applyfunc(sp.expand).is_zero_matrix
        Z.append(sum((outer(X[i],Y0[n-i]) for i in range(n+1)),sp.zeros(16,1)))
        W0=sum((dual[n-i].T*Z[i].T for i in range(n+1)),sp.zeros(6,16))
        coeff=sp.eye(16)[:,list(ids)]*W0
        row=sp.Matrix([[sp.expand(coeff[j,k]-coeff[k,j]) for j,k in pairs]])
        block.append((row*U).applyfunc(sp.expand))
    assert exact(sp.Matrix.vstack(*block)).rank()==m//2
    blocks+=block
T1=sp.Matrix.vstack(*blocks)
assert T1.shape==(8,40) and exact(T1).rank()==6
orbit=[]
for side in (0,1):
    for j,k in product(I4,repeat=2):
        G=sp.zeros(4)
        G[j,k]=1
        L=outer(G,sp.eye(4)) if not side else outer(sp.eye(4),G)
        O=L*M+M*L.T
        orbit.append(sp.Matrix([O[a,b] for a,b in pairs]))
O=sp.Matrix.hstack(*orbit)
assert exact(O).rank()==31
C=rr(U.T)[1]
Z=exact(U[list(C),:]).inv()*exact(O[list(C),:])
assert (exact(U)*Z-exact(O)).is_zero_matrix
assert (exact(T1)*Z).is_zero_matrix
print("PASS exact T1 with ranks 1,1,2,2; total 6; orbit 31 in kernel",flush=True)
PYTHON
python3 -B -P "$tmp/checkjet.py"
```

四十次元の接空間で定数項階数4、局所階数1,1,2,2、総階数6。
二位置軌道の次元31。主小行列式の初項は次数8、指定した差の初項は次数2である。

## 二つの剰余写像と有限証明書

両符号で四次中心の次元5、四つの導分行列の階数189、非零ファイバーの
隅のトレース階数64を確認する。中心持上げの一次障害の階数零は剰余計算である。
点の局所長は2,2,4,4、二周期の二次ジェットで得る主Pfaffianの初項は次数4。
中心の全次数の議論、対合付き形式底と被約開の証明は本文で別に行う。

```bash
cp "$tmp/point.py" "$tmp/reproduce.py"
cat >>"$tmp/reproduce.py" <<'PYTHON'
import verify_external_point_smoothing as S
import verify_external_period_slice as T
import verify_external_center_open as O
import verify_external_center_tangent as J
def reduce(x,i):
    a,b=sp.expand(x).as_real_imag()
    assert a.is_Rational and b.is_Rational
    u=a+i*b
    return int(u.p)*pow(int(u.q),-1,97)%97
import verify_external_finite_window as A0
for i in (22,75):
    mod=dict(prime=97,tensor=[reduce(x,i) for x in v])
    a=A0.certificate(mod)
    assert a['adjacent_ranks']==[6,6] and a['opposite_rank_lower_bound']==12
    assert a['affine_tangent_dimension_upper_bound']==76
    assert a['affine_orbit_dimension_lower_bound']==61
    assert [x.get('groebner_degrees',[]) for x in a['finite_left_point_support']]==[[9,9,10],[1,1],[1],[]]
    j=S.certificate(data,97,i)
    assert j['exact_coordinate_local_lengths']==[2,2,4,4]
    assert j['local_equivariant_smoothing_ranks']==[1,1,2,2]
    t=j['common_quantum_frame_jet']
    assert t['neutral_base_six_pfaffian_rows']==[1,2,3,6,8,12]
    assert t['neutral_base_nonzero_coefficient_degree']==4
    r=T.certificate(mod,i)
    assert [e['normal'] for e in r['normal_characters_order_one_i_minus_one_minus_i']]==[3,2,6,4]
    print("PASS point, tangent and period",i,flush=True)
    o=O.certificate(data,97,i)
    assert o['exact_quartic_center_dimension']==5
    assert o['derivation_fourier_ranks']==[189]*4
    assert o['nonzero_fiber_corner_trace_rank']==64
    assert J.certificate(mod)['center_lifting_obstruction_rank_mod_prime']==0
    print("PASS finite center checks",i,flush=True)
PYTHON
python3 -B -P "$tmp/reproduce.py"
```
