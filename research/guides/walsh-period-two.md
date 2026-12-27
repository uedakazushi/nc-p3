# Walsh単独の最小周期二の閉包

[七成分の証明](../../sections/walsh_period_two_contact.tex)は、楕円八次被覆型と30節点四次三様体型の交叉のうち反対曲線が滑らかな開部分 D に接する成分を決める。
[全交叉表](../../sections/higher_incidence.tex)の所属と最小周期が同じでも、D の一般点と特殊化先は区別される。
交叉の既約分解を繰り返して得る64個は成分交叉についての集合であり、周期条件を加えるとこの64個では足りない。

## 周期と全交叉表

~~~sh
python3 computations/verify_higher_incidence.py
~~~

17成分の116個の非空交叉、53個の指定層、最初の59個の既約部分と反復した64個を調べる。
幾何的入力は本文に依存する。指定層のうち最小周期二が可能な七つと四が可能な一つを加えて61通りとなることは、本文の exact-support-periods を使う。

## 固有空間ごとの検算

表の数値は二法線の行列式で証明した。独立の検算では巡回群の表現環で各固有次元を取る。
固有値は n 乗根の指数で入力する。L、M、F は各切断と鉛筆、e と z は H¹ と差の束の平方での指数である。
積商の完全列から K を作る。制限写像の源に余核を加え、標的を引き、最高の指標を除き、さらに枠の差を引く。
結果が一つの指標であることと、指数 n/2 を与える軸を検査する。
余核双対は本文の同変随伴公式を用いるため、この検算はその公式自体の独立な証明を含まない。

反転では固定点の符号から可能な固有次元を、平行移動では位数二と四の全ての z と鉛筆の固有値の無順序対を調べる。
C₂ の反転で二束とも跡が非零の組は差が非零二捩れなら生じない。
C₄ の線型部分を持つ非平行移動は本文で基点を示して排除した。
整数の多重集合だけを用い、標数零での指標分解を検査する。

~~~sh
python3 -P - <<'PY'
from collections import Counter
from itertools import combinations,combinations_with_replacement,product
def check(n,L,M,F,e,z,expect):
    pair=lambda A,B:[(a+b)%n for a,b in product(A,B)]
    wedge=lambda A:[(a+b)%n for a,b in combinations(A,2)]
    sym=lambda A:[(a+b)%n for a,b in combinations_with_replacement(A,2)]
    dual=lambda A:[(-a)%n for a in A]
    N=list(range(n))*(8//n)
    K=pair(L,M)+F
    for a in N: K.remove(a)
    assert len(K)==10
    chars=[]
    for x,y,r in [(L,M,z),(M,L,-z)]:
        A=pair(sym(dual(x)),wedge(dual(y)))
        B=wedge(dual(K))
        delta=(sum(x)+e+r)%n
        top=(-sum(F)-e)%n
        pos=pair(A+[(-delta)%n],[-top])+[0]
        neg=pair(B,[-top])+pair(y,dual(y))
        assert Counter(pos)>=Counter(neg)
        c,=(Counter(pos)-Counter(neg)).elements()
        chars.append(c)
    assert tuple(j for j,c in enumerate(chars) if c==n//2)==expect
both=(0,1)
for a,b in product([1,2,3],repeat=2):
    if a%2 and b%2: continue
    check(2,[0]*(4-a)+[1]*a,[0]*(4-b)+[1]*b,[0,1],1,0,
          tuple(i for i,x in enumerate([a,b]) if x%2))
for n in [2,4]:
    L=list(range(n))*(4//n)
    for z in range(n):
        count=Counter()
        for i,j in combinations_with_replacement(range(n),2):
            S=(i+j)%n
            if n==2: expect=both if S!=z else ()
            elif z%2==0: expect=both if S==z else ()
            elif S==z: expect=(0,)
            elif S==(-z)%4: expect=(1,)
            else: expect=()
            check(n,L,L,[i,j],0,z,expect)
            if expect: count[expect,i==j]+=1
        print(n,z,sorted(count.items()))
print('PASS')
PY
~~~

出力は位数、z、負の軸の番号と鉛筆が単一固有値かどうかによる組数である。位数四で z が偶数なら対向一組、単一固有値二組で両軸が負となる。奇数なら各軸で隣接二組ずつとなる。最後に PASS を得る。
