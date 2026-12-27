# 割線を標識する周期一の像

[曲線と像閉包](../../sections/graded_chord_model.tex)・[正規化と通常類](../../sections/graded_chord_branches.tex)・[楕円八次被覆型の上界](../../sections/graded_reflection_modality.tex)。

二次式二本で復元した曲線の直線成分を全て挙げる。相異なる二つの節点を端点とし、鉛筆の制限が端点座標の平方で張られるものだけに標識を許す。標識を固定した同型と標識を忘れた同型を区別する。四枠付きの完備局所枝は標識の数だけある。一交換子成分からの通常類を数えるときは曲線自己同型で標識の軌道を取る。全通常類は二束を交換する元を、二束をそれぞれ保つ群の共役で割る。

## 整数と有理数による検算

前半は節点環で総次数四の全順序付き正分割を走査する。辺 i は節点 i から次の節点へ向ける。
節点と辺内部の係数への置換から、どの固有値でも失う次元の下界を数える。
二角形のときも二つの端点の交換と二辺の交換は独立である。
置換がない場合は鉛筆が一固有空間に含まれる場合だけ倍率の位数が 2d の約数となる。
原始 n 乗根の d 乗はこのとき符号であり、n が d を割るかだけで決まる。

後半は三つの通常類を与える四直線の例を有理数上で確認する。
節点の評価を (1,i) とし、最後の辺だけ始点と同じ混合係数を置く。
選んだ標識で第二束の貼合せ符号を反転して積写像を作り、
鉛筆を消す双対六空間を関係に移す。全次数の認証は原稿の環状曲線定理による。

~~~sh
python3 - <<'PY'
from itertools import product
from math import prod
from sympy import Matrix, zeros, symbols, gcd
def defect(p):
    left=set(p)
    k=len(left)
    while left:
        k-=1
        x=next(iter(left))
        while x in left:
            left.remove(x)
            x=p[x]
    return k
counts=[0,0,0]
for m in range(2,5):
    for d in product(range(1,4),repeat=m):
        if sum(d)!=4: continue
        counts[0]+=1
        coord=[(i,j) for i,h in enumerate(d) for j in range(2*h)]
        for a,s in product(range(m),(1,-1)):
            perm={}
            for i,j in coord:
                start=(a+s*i)%m
                u=(start-(s<0))%m
                if d[u]!=d[i]: break
                perm[i,j]=(start,0) if j==0 else (u,j if s==1 else 2*d[i]-j)
            else:
                if a or s<0:
                    counts[1]+=1
                    assert defect(perm)>=3
        for orders in product(*[[n for n in range(1,2*h+1) if 2*h%n==0] for h in d]):
            if prod(-1 if h%n else 1 for h,n in zip(d,orders))!=-1: continue
            delta=sum(2*h-2*h//n for h,n in zip(d,orders))
            if delta<3:
                counts[2]+=1
                assert [(h,n) for h,n in zip(d,orders) if n>1]==[(1,2)]
assert counts==[7,15,12],counts
x=symbols('x')
W=Matrix([[1,i] for i in range(4)]+[[0,0]]*3+[[1,3]])
for i in range(4):
    j=(i+1)%4
    a,b=W[i,:]+x*W[4+i,:]+x**2*(-1 if i==3 else 1)*W[j,:]
    assert gcd(a,b)==1 and W[j,0]!=0
    if i==3:
        assert Matrix.vstack(W[i,:],W[4+i,:]).det()==0
        assert Matrix.vstack(W[j,:],W[4+i,:]).det()!=0
for mark in range(3):
    U=W.copy()
    mul=zeros(8,16)
    for i in range(4):
        j=(i+1)%4
        sign=-1 if i==mark else 1
        if i>mark: U[i,:]=-U[i,:]
        if i>mark: U[4+i,:]=-U[4+i,:]
        mul[i,5*i]=1
        mul[4+i,4*i+j]=sign
        mul[4+i,4*j+i]=1
    R=Matrix.hstack(*U.T.nullspace()).T*mul
    Rt=R[:,[4*j+i for i in range(4) for j in range(4)]]
    assert mul.rank()==8 and R.rank()==6 and (R-Rt).rank()==1 and (R+Rt).rank()==5
    assert Matrix.vstack(R,Rt).rank()==6
print('Polygon permutations, scalar losses and chord relations verified',counts)
PY
~~~
