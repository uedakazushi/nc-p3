# Walsh 表示の反対切断の検算

[証明](../../sections/walsh_rank_divisor.tex)のうち有理数上の多項式恒等式と有限な符号の確認を取り出す。リポジトリの Python と SymPy で実行し、四行とも OK を確認する。

* 対角 d と差 H から全行和・列和が零の N を復元し、九つの余因子、非対角積 W = P²、対角ブロックの行列式 F を展開する。F = 0 のパラメータ表示では交代積 J も比較する。分母を払った恒等式は特殊値にも成立する。逆写像の定義域は証明に従う。
* 二つの節点代表ではヤコビアンを調べ、量子点の巡回商では二つの重み集合を比較する。固定部の判別式は交代積と移動で反転する座標を消去した後のものを計算する。
* H = 0 では差 1, 2, 3 ごとに対称な位置の二成分の比が ±1 または両方が零となる。全対がある8通り、欠ける一対と残る二符号を選ぶ12通りを調べる。各差の反対ブロックは他の差と行も列も共有しないので、像と各列の台を調べる際に非零な対ごとに共通因子を除ける。ここでは非対角ブロックだけを作り、偶奇両側で行の比例、縮約の階数、台の交わりを検査する。独立に倍率を除いた配列そのものを正則な四位置テンソルとみなす必要はない。対角ブロックの可逆性は F で別に判定する。

この検算は反対階数16の全ファイバーに関する判定を含まない。

```sh
python3 - <<'PY'
from itertools import permutations, product
from sympy import Matrix, Rational, expand, prod, symbols
d0,d1,d2,H,a,b=symbols("d0 d1 d2 H a b")
d=[d0,d1,d2]
s=sum(d)
F=expand(2*sum(t*t for t in d)-s*s)
N=Matrix.diag(*d)
for i in range(3):
    j,k=(i+1)%3,(i+2)%3
    N[i,j]=(2*d[k]-s-H)/2
    N[j,i]=N[i,j]+H
assert all(expand(sum(v))==0 for v in [N[i,:] for i in range(3)]+[N[:,i] for i in range(3)])
assert all(expand(N.cofactor(i,j)-(H*H-F)/4)==0 for i,j in product(range(3),repeat=2))
W=prod(N[i,j] for i,j in permutations(range(3),2))
assert expand(64*W-prod((2*t-s)**2-H**2 for t in d))==0
u,v,w=symbols("u v w")
assert expand(prod(u+i*v+j*w for i,j in product((1,-1),repeat=2))-F.subs(dict(zip(d,[u*u,v*v,w*w]))))==0
sub=dict(zip(d,[(a+b)**2,b*b,a*a]))
assert F.subs(sub).expand()==0
P2,P3,D3=2*(a*a+b*b+(a+b)**2),4*a*b*(a+b),(a+2*b)*((a+2*b)**2-9*a*a)
assert expand(16*prod(d).subs(sub)-P3**2)==0
J=prod(d[i]-d[(i+1)%3] for i in range(3))
assert expand(16*J.subs(sub)+P3*D3)==0
assert expand(256*W.subs(sub)-(P3**2-P2*H**2)**2+4*H**6)==0
assert expand(D3**2-P2**3+27*P3**2)==0
r=symbols('r')
assert expand(64*W.subs({d0:r,d1:0,d2:r,H:1})-4*r*r+1)==0
print("cone and six off-diagonal entries OK")
for t in (Rational(1,4),Rational(-1,4)):
    point=(4*t,t,t)
    vals=dict(zip(d,point))
    planes=[2*j-s for j in d]
    u0,u1,u2=[g.subs(vals) for g in planes]
    assert u0**2!=1 and u1**2==u2**2==1
    assert Matrix([F,planes[1],planes[2]]).jacobian(d).det().subs(vals)!=0
    x=s.subs(vals)/(8*prod(point))
    y=1/(256*prod(point)**2)
    assert (x,y)==(3,1)
assert {(5*k%12,k%12) for k in range(12)}=={
    ((2*i+3*j)%12,(-2*i+3*j)%12) for i,j in product(range(6),range(4))}
print("nodes at x=3 and cyclic quotient 1/12(1,5) OK")

from sympy import discriminant
b,c,t,z=symbols("b c t z")
assert discriminant(z**3-b*z*z+c*z,z)==expand(c*c*(b*b-4*c))
assert discriminant(z**3+c*z,z)==-4*c**3
for row,f,g in [
    ((1,1,t),-1-2*t,2*(t+1)),
    ((t,t,1),-t*(t+2),(t+1)**2),
]:
    vals={j:(row[i]-sum(row))/2 for i,j in enumerate(d)}
    assert expand(F.subs(vals)-f)==expand(1-f-g)==0
print("fixed curves and lengths OK")

# Full and missing pairs in the two opposite images.
E=range(4)
seen=set()
for signs in product((-1,0,1),repeat=3):
    if signs.count(0)>1:
        continue
    pairs={}
    for b,c in permutations(range(3),2):
        pairs[b,c]=1 if b<c and signs[(b^c)-1] else signs[(b^c)-1]
    M=Matrix.zeros(16,16)
    for (b,c),v in pairs.items():
        for i in E:
            j,k,l=i^b,i^b^c,i^c
            M[4*i+k,4*j+l]=(-1)**((i>>1)*((b^c)&1))*v
    n=3-signs.count(0)
    assert M.rank()==2*n
    for side,A in enumerate((M,M.T)):
        support=set()
        factors=[None]+[signs[h-1]*(-1 if h==3 and not side else 1) for h in (1,2,3)]
        for i,j in permutations(E,2):
            assert A[4*i+j,:]==factors[i^j]*A[4*j+i,:]
            B=A[:,4*i+j].reshape(4,4)
            if factors[i^j]:
                expected=set(E)-{i^3,j^3}
                assert B.rank()==2
                assert {k for k in E if any(B[k,:])}==expected
                assert {k for k in E if any(B[:,k])}==expected
                support.add(tuple(sorted(expected)))
            else:
                assert B==Matrix.zeros(4)
        assert {i for x,y in permutations(support,2) for i in set(x)&set(y)}==set(E)
        if n==3:
            assert prod(factors[1:])==prod(signs)*(1 if side else -1)
    seen.add(signs)
assert len(seen)==20
print("opposite projections on all 20 sign and zero patterns OK")
PY
```
