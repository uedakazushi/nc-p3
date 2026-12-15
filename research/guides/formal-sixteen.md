# 位数十六の四型を局所環で降ろす

[線型上界の証明](../../sections/formal_linear_eighth.tex)で用いる整数と円分体上の検査。型の網羅には [射影上界の計算](family-descent.md) を先に使う。新しい検査は既存の検証器の巡回表、三文字の関係行列と Singular の実行関数だけを利用する。体上の全支持階数の排除や固定as4の標準形は入力しない。

A、B′、C の三型では巡回倍率、許容語の独立な文字数行の Smith 因子を調べる。残りの行列の議論には本文の可逆性と固有値の計算を使う。S 型だけは次の完全検査を行う。

* 語順は 0,1,2,3 の辞書順。十六軌道の全ビット列から開始する。閉点で非零な係数の選択に限り零非零で場合分けする。
* 各切断の行空間と列空間に座標軸がないこと、階数1の台と小行列式の必要条件で75通り、各文字での評価で41通り。逆指標のブロックは二回の巡回で決まる。
* 全小行列式は非零台に制限せず先に作る。係数体は原始十六乗根を添加した有理数体。規格化可能性は完備局所環の単元の冪根による。35通りは閉点で矛盾し、4通りは三次の階数が不足する。
* 2通りで支持外の変数列のイデアル D を、その二乗と規格化した小行列式の和で割る。全剰余が零であることから局所環上で D が消える。単に閉点で消えるだけでは十分でない。

リポジトリ直下で、python-flint と Singular が使える環境で実行する。Python の assert を有効にする。

```sh
PYTHONPATH=computations python3 -P - <<'PY'
assert __debug__
from itertools import product, combinations, permutations
from flint import fmpz_mat
from verify_order_sixteen_support import data, verify, cubic, types, word

for k,(exp,rk) in enumerate(types[:3]):
    V,L,T=data(exp,rk)
    def f(w):
        return T[tuple(map(int,w))]
    def same(x,y,h=0):
        i,e=f(x)
        j,g=f(y)
        assert i==j and (e-g-h)%16==0
    u='01'
    if k==0:
        same('3332','3323',1)
        for i in u:
            same('2'+i+'22',i+'222',13)
            for j in u:
                same(i+'23'+j,j+i+'23',7)
                same('2'+i+j+'3',i+j+'32',13)
                same('2'+i+'3'+j,j+'2'+i+'3',7)
    else:
        for i in u:
            for j,h in product(u,repeat=2):
                same(i+j+'3'+h,h+i+j+'3',7)
            if k==1:
                same('2'+i+'22',i+'222',13)
                same('2'+i+'33',i+'332',13)
                for a,b in [('23','323'),('32','332')]:
                    same(a+i+'3',i+b,2)
                same('233'+i,i+'233',7)
                same('323'+i,i+'323',7)
            else:
                same('2333','3233',-5)
                same('23'+i+'2',i+'223',6)
                same('32'+i+'2',i+'232',6)
                same('232'+i,i+'232',7)
                same('322'+i,i+'322',7)
                same('22'+i+'3',i+'322',2)
                same('223'+i,i+'223',7)
    Wt={tuple(w.count(i) for i in range(4)) for w in V}
    Gt={(a+b,c,d) for a,b,c,d in Wt}
    for rows,n,maxsize in [(Wt,4,3),(Gt,3,2)]:
        for d in range(1,maxsize+1):
            for q in combinations(rows,d):
                if not all(map(any,zip(*q))):continue
                e=int(fmpz_mat(q).snf()[d-1,d-1])
                assert not e or e%8!=0
print('A B C phases and Smith exponents')

def minors(u,v,r):
    d=r+1
    for rows,cols in product(combinations(u,d),combinations(v,d)):
        poly=[]
        for p in permutations(range(d)):
            q=[I[a+cols[p[j]]] for j,a in enumerate(rows)]
            inv=sum(p[i]>p[j] for i,j in combinations(range(d),2))
            poly.append((sum(1<<i for i in set(t[0] for t in q)),
                         [i for i,h in q],(8*inv+sum(h for i,h in q))%16))
        yield poly

def possible(m):
    for u,v,r in blocks:
        pairs=[(a,b) for a,b in product(u,v) if (m>>I[a+b][0])&1]
        l=len({a for a,b in pairs})
        h=len({b for a,b in pairs})
        if min(l,h)<=r or (r==1 and l*h!=len(pairs)):return False
    return all(sum((mask&m)==mask for mask,q,e in poly)!=1 for poly in eq)
x,r=types[3]
W,blocks,I=data(x,r)
eq=[p for block in blocks for p in minors(*block)]
X=[m for m in range(2**len(W)) if possible(m)]
assert len(X)==75
def evaluate(m):
    E={q[:2] for q,(i,h) in I.items() if m>>i&1}
    return all(sum((a,b) in E for b in range(4))>=3 and
               sum((b,a) in E for b in range(4))>=3 for a in range(4))
X=[m for m in X if evaluate(m)]
assert len(X)==41
syms=['v%d'%i for i in range(16)]
polys=['+'.join('z^%d*'%k+'*'.join(syms[i] for i in u)
                for b,u,k in poly) for poly in eq]
R='ring R=(0,z),('+','.join(syms)+',s),dp;minpoly=z^8+1;option(redSB);'
R+='ideal F='+','.join(polys)+';'
for m in X:
    active=[i for i in range(16) if m>>i&1]
    basis=[]
    for i in active:
        A=fmpz_mat([[W[t].count(j) for j in range(4)] for t in basis+[i]])
        if A.rank()>len(basis):basis.append(i)
    init=R+'ideal I=F,s*'+'*'.join(syms[i] for i in active)+'-1,'
    init+=','.join('v%d-1'%i for i in basis)+';'
    lost=[i for i in range(16) if i not in active]
    init+='ideal D='+(','.join(syms[i] for i in lost) or '0')+';'
    if m in (2032,47118):
        assert len(basis)==3
        weights=[[W[t].count(i) for i in range(4)] for t in basis]
        assert int(fmpz_mat(weights).snf()[2,2])==4
        verify(init,'ideal H=std(I+D^2);print(size(reduce(D,H)));',['0'])
        print(m,'off-support zero')
    elif m in (15663,15679,32736,65504):
        ranks=[11,11,10,10] if m<20000 else [10,10,11,11]
        test='ideal G=std(I+D);'
        test+=''.join('print(deg(reduce(v%d,G)));'%i for i in active)
        verify(init,test+cubic(x,I,m),['0']*len(active)+list(map(str,ranks)))
        print(m,'cubic rank',sum(ranks))
    else:
        verify(init,'print(reduce(1,std(I+D)));',['0'])
print('PASS: 75, 41, 6, 2')
PY
```

期待する出力

```text
A B C phases and Smith exponents
2032 off-support zero
15663 cubic rank 42
15679 cubic rank 42
32736 cubic rank 42
47118 off-support zero
65504 cubic rank 42
PASS: 75, 41, 6, 2
```
