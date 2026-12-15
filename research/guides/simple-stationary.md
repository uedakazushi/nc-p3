# 固有値がすべて異なる定スペクトル成分

[主原稿](../../sections/graded_simple_stationary.tex)の補題と定理に対応する。
[直前の検査](stationary-spectra.md)の remaining から固有値の相異なる六行を取り、同じ関数で巡回支持と小行列式を作る。独立の資料を読み込まず、この二つのガイドのコードだけで再現できる。リポジトリ直下で Python、python-flint と SymPy 1.14.0 を使う。Smith 変換の選択を変えると残る三変数の名前と式は変わり得る。

番号は二項式の検査後の全51支持の列挙順（0から）。行ごとに番号、位数、Smith 分解の各枝での残余次元の列、特殊化の重み、底の語の巡回代表数、追加の代表を表示する。底は位数6なら本文の非置換六語、他は置換語のうち支持に入るもの。重み欄の横線は小さい非負重みが見つからなかった場合で、排除には使わない。位数8で底が二語のものは番号26が 0213 と 0312、31が 0132 と 0231。位数10で全支持の normal は各代表、原始40乗根の指数、残余三変数の指数。Gröbner 基底の比較は飽和後の消去イデアルについて行う。空でない支持の点すべての正則性は仮定しない。成分に必要な一般点の正則性と、支持が変わるときの包含は本文を使う。

```sh
python3 - <<'PY'
from pathlib import Path
lib=Path('research/guides/stationary-spectra.md').read_text()
exec(lib[lib.index('from itertools import combinations'):lib.index('def canon')]+lib[lib.index('def charts'):lib.index('count=0',lib.index('def charts'))])
cases=[(5,(1,2,3,4),[(0,1,2)]),(6,(0,1,3,5),[(0,1,2)]),(6,(0,2,3,4),[(0,1,2)]),(8,(1,3,5,7),[(0,2,2),(0,2,4),(2,2,4)]),(10,(1,3,7,9),[(0,2,4)]),(16,(1,5,9,13),[(2,2,6),(2,6,6)])]
def cases_iter():
 for n,x,bs in cases:
    for b in bs:
        v,w,I,P,R,S=charts(n,x,b)
        for t in S:
            r=filter_chart(n,x,b,I,P,R,t)
            if r:yield (n,x,b,v,w,I,P,R,t,r)
from sympy import Matrix, ZZ, symbols, cyclotomic_poly, groebner, prod
from sympy.matrices.normalforms import smith_normal_decomp
def reduction(w,t,eq,higher,n):
    H,U=fmpz_mat([w[i] for i in t]).hnf(transform=True)
    U=Matrix(U.tolist()); Ui=U.inv()
    L=Matrix(eq)[:,:-1]*Ui
    assert (U*Matrix([w[i] for i in t]))[4:,:].is_zero_matrix
    assert L[:,:4].is_zero_matrix
    D,A,B=smith_normal_decomp(L[:,4:],domain=ZZ)
    e=A*Matrix(eq)[:,-1]
    r=D.rank()
    assert all(y%(2*n)==0 for y in list(e)[r:])
    assert A*L[:,4:]*B==D and abs(U.det()*A.det()*B.det())==1
    assert all(D[i,i] in [1,2] for i in range(r))
    assert all(not D[i,j] for i in range(D.rows) for j in range(D.cols) if i!=j)
    for z in product(*(range(int(D[i,i])) for i in range(r))):
        d=Matrix([(e[i]+2*n*z[i])/D[i,i] for i in range(r)])
        polys=[]
        for rel in higher:
            E=Matrix([[a.count(i) for i in t] for a,k in rel])*Ui[:,4:]*B
            assert len(set(tuple(h) for h in (Matrix([[a.count(i) for i in t] for a,k in rel])*Ui[:,:4]).tolist()))==1
            V=(E[:,:r]*d+Matrix([k for a,k in rel]))*2
            vals=[(tuple(int(u) for u in E[i,r:]),int((V[i]-V[0])%(4*n))) for i in range(len(rel))]
            assert all(y.is_integer for y in V)
            q=tuple(map(min,zip(*[a for a,k in vals])))
            vals=[(tuple(i-j for i,j in zip(a,q)),k) for a,k in vals]
            polys.append(min(tuple(sorted((a,(k-y)%(4*n)) for a,k in vals)) for b,y in vals))
        T=Ui[:,4:]*B
        yield sorted(set(polys)),2*T[:,:r]*d,T[:,r:]

X,Y,Z,Q,F=symbols('X Y Z Q F')
counts=Counter()
for j,(n,x,b,v,w,I,P,R,t,r) in enumerate(cases_iter()):
    a=(X,Y,Z)[:r[0]-4]
    cyl=cyclotomic_poly(4*n,F)
    parts=list(reduction(w,t,*equations(n,x,b,I,P,R,t),n))
    assert len(parts)==r[2]
    dims=[]
    for l,d,T in parts:
        pol=[sum(F**k*prod(q**i for q,i in zip(a,e)) for e,k in line) for line in l]
        G=groebner(pol+[cyl,Q*prod(a)-1],Q,*a,F,domain='QQ')
        if list(G)==[1]:continue
        if n==10 and len(t)==14:
            c=F**4
            assert [g for g in G if not g.has(Q)]==[
                X**2-2*c**2*X+c*Y**2+2*Y,
                ((X+c**3*Y)*(Z-1)).expand(),
                ((Y*Z+Y-2*(c**3-c**2+c-1))*(Z-1)).expand(),cyl]
            assert all(u.is_integer for u in d)
            print('normal',[(v[i],int(u%40),tuple(m)) for i,u,m in zip(t,d,T.tolist())])
            dims.append('curves')
        elif not l:
            dims.append(len(a))
        else:
            rows=[g for g in G if not g.has(Q) and g!=cyl]
            assert len(rows)==len(a)
            assert all(not (g-q).has(*a) for q,g in zip(a,rows))
            dims.append(0)
    if not dims:
        counts[n,'empty']+=1
        continue
    counts[n,'nonempty']+=1
    base=[i for i in t if w[i]==(1,1,1,1) or n==6 and v[i] in ['0013','0031','0103','1223','1232','1322']]
    co=next((u for u in product(range(4),repeat=4)
        if all((sum(a*b for a,b in zip(w[i],u))-sum(u)==0 if i in base else
                sum(a*b for a,b in zip(w[i],u))>sum(u)) for i in t)),None)
    print(j,n,dims,'-' if co is None else ''.join(map(str,co)),len(base),*[v[i] for i in t if i not in base])
assert j==50
print(j+1,sorted(counts.items()))
PY
```

```text
0 5 [1] 2010 6 0001 0222 0303
1 5 [0, 0] 1101 6 0001 0303 1113
2 5 [0, 0] 1110 6 0001 0222 1212
4 5 [1] 1200 6 0001 1113 1212
8 5 [0, 0] 0023 6 0222 0303 2333
10 5 [1] 0102 6 0303 1113 2333
13 5 [1] 0021 6 0222 1212 2333
16 5 [0, 0] 0111 6 1113 1212 2333
23 6 [0, 0] 0101 6 1112 1133 1313 2333
24 6 [0, 0] 0100 6 0111 1313
25 6 [0, 0] 0001 6 0333 1313
26 8 [0] - 2 0002 0033 0222 1113 1122 1333
27 8 [0, 0] 2201 6 0002 0011 0303 1113
28 8 [0, 0] 2210 6 0002 0011 1113 1212
29 8 [0, 0] 0023 6 0222 0303 1333 2233
30 8 [0, 0] 0032 6 0222 1212 1333 2233
31 8 [0] - 2 0002 0011 0222 1113 1333 2233
32 10 [0, 0] 1110 6 0002 0111 1212
33 10 [0, 0] 0203 6 0111 0303 1333
34 10 [0] 3202 6 0002 0033 0111 0303 1333
35 10 [0] - 6 0002 0033 0111 0303 1212 1333
36 10 [0, 0] 1011 6 0002 0303 2223
37 10 [0] 2230 6 0002 0111 1122 1212 2223
38 10 [0] - 6 0002 0111 0303 1122 1212 2223
39 10 [0] 2023 6 0002 0033 0303 1333 2223
40 10 [0] - 6 0002 0033 0111 0303 1122 1333 2223
41 10 [0, 0] 0032 6 1212 1333 2223
42 10 [0] - 6 0002 0033 0303 1212 1333 2223
43 10 [0] 0322 6 0111 1122 1212 1333 2223
44 10 [0] - 6 0002 0033 0111 1122 1212 1333 2223
45 10 [0] - 6 0111 0303 1122 1212 1333 2223
normal [('0002', 24, (0, 0, 0)), ('0033', 32, (0, 0, 0)), ('0111', 0, (0, 0, 0)), ('0123', 0, (0, 0, 0)), ('0132', 32, (0, 0, 0)), ('0213', 24, (0, 0, 0)), ('0231', 0, (0, 0, 0)), ('0303', 0, (0, 0, 1)), ('0312', 8, (0, 0, 0)), ('0321', 32, (0, 0, 0)), ('1122', 24, (1, 0, 0)), ('1212', 0, (0, 1, 0)), ('1333', 0, (0, 0, 0)), ('2223', 0, (1, 0, 0))]
46 10 ['curves'] - 6 0002 0033 0111 0303 1122 1212 1333 2223
51 [((5, 'empty'), 15), ((5, 'nonempty'), 8), ((6, 'nonempty'), 3), ((8, 'nonempty'), 6), ((10, 'nonempty'), 15), ((16, 'empty'), 4)]
```

## 重複固有値

[位数十六](../../sections/graded_sixteenth_order.tex)と[位数八](../../sections/graded_eighth_repeated.tex)で使う文字種の列挙、三文字の行列式の120組、三重固有値での評価の検算。下の列挙は総和だけであり、和の関係がない隣接対はさらに落とす。特に最後の二行では bc が使えない。三次の縮約は h の平方を負一として有理数上でイデアル所属を検査する。

```sh
python3 - <<'PY'
from itertools import combinations,permutations,product
from sympy import Matrix, symbols, groebner
def words(n,x):
    for w in product(range(len(x)),repeat=4):
        if sum(x[i] for i in w)%n:continue
        if min(w[i:]+w[:i] for i in range(4))==w:
            yield ''.join("Ubc"[i] for i in w)
for n,x in [(16,(1,5,9)),(16,(1,5,13)),(16,(1,9,13)),
            (8,(1,3,7)),(8,(1,3,5)),(8,(1,7,5))]:
    print(n,x,*words(n,x))
triples=[u for u in product(range(4),repeat=3) if sum(u)==3]
def canon(rows):
    return min(sorted(''.join(str(u[j]) for j in p) for u in rows)
        for p in permutations(range(3)))
D=set()
for R in combinations(triples,3):
    det=abs(Matrix(R).det())
    if det and det%4==0:
        assert det==12
        D.add(tuple(canon(R)))
print('triples',sorted(D))
assert {u for u in triples if (u[0]+2*u[1])%4==0}=={(0,0,3),(0,2,1),(2,1,0)}
a,b,d,h=symbols('a b d h')
R=Matrix([[-b,a,0],[-h*a,d,b],[0,-b,d]])
J=[R.extract(i,j).det() for i in combinations(range(3),2) for j in combinations(range(3),2)]
G=groebner(J+[h*h+1],a,b,d,h)
assert all(G.reduce(i*i)[1]==0 for i in [a,b,d])
print('three squares in the ideal')
PY
```

```text
16 (1, 5, 9) UUbc UUcb UbUc Ubbb bccc
16 (1, 5, 13) UUUc Ubbb Ubcc Ucbc Uccb
16 (1, 9, 13) UUUc Ubbc Ubcb Ucbb bccc
8 (1, 3, 7) UUbb UUcc UbUb UcUc bbbc bccc
8 (1, 3, 5) UUUc UUbb UbUb Uccc bbcc bcbc
8 (1, 7, 5) UUUc UUbb UbUb Uccc bbcc bcbc
triples [('003', '021', '201'), ('003', '021', '210')]
three squares in the ideal
```
