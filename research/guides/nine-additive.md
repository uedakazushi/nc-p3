# 有限辺被覆と選択三角形の加法表示

## 被覆で使う仮定

[有限辺の補題](../../sections/finite_two_mark_overlap.tex)はAS点を通る周囲成分ごとの主張である。次の順で使う。

1. [生成点](../../sections/global_component_coverage.tex)へ各内部次数で bar 完全性を移す。全次数の同時開性は使わない。点対応の射影性から有限性は開で、幾何学的一般点でも四辺有限。ここまで点の被約性は要らない。
2. [最小次元](../../sections/clifford_complete_deformation.tex)は二軸での所属と、二軸がないときの射影次元75以上を与える。ちょうど一軸なら、一般点での純テンソルの不在と階数十のモナドによる証明に加え、[固定軸の次元](../../sections/finite_axis_size.tex)からも上界74を得る。後者は非局所自由な層や二元商を含めた上界である。二証明は有限辺の余法線下界を共有する。
3. 両軸がないときだけ[一般点の被約性](../../sections/finite_generic_reduced.tex)を用いる。[二印の規格化](../../sections/finite_two_simple_marks.tex)で印を選ぶのは被約な開部分上の有限エタール被覆の開部分である。幾何学的一般点の各選択で、枠の重複11と射影次元下界から必要な次元は26以上。特殊点での安定性や閉軌道をここで仮定しない。
4. 未知成分を仮定した[全四辺の階数一](../../sections/finite_two_mark_all_four.tex)と[九正則性](../../sections/finite_two_mark_four_lines.tex)までは共通入力である。九正則性の最後には[二式の有限射影](../../sections/two_mark_square_projection.tex)も使える。[九組の核](../../sections/nine_kernel_identification.tex)で七方向が反対同定を与え、非零第一拡大の相手も高々二つになる。これらの入力を一般の二十点へ課すことはできない。
5. [局所四色と加法表示](../../sections/nine_extension_graphs.tex)で同じ三角形の色は一つ、各色三辺以上、隣接色の伝播、拡大グラフの条件を確認する。以下の検算はこの組合せ段階に限る。加法表示から一色の共線性だけで十一点以上が共面となる。三次評価の全射性と矛盾する。これで未知成分の生成点を除けば閉包の被覆を得る。特殊点で軸や被約性を要求しない。

## 検算

まず局所四型を台の全選択とマッチングの全補完で調べる。次に代表を取らず、二行の差を一行目で列を整列して全置換で検査する。三部の各大きさについて、法四の色、強制される拡大辺、二つの中心で八閉路ができることを独立に確認する。三点の部の欠ける標識も全て動かす。いずれも整数演算である。任意個の成分と追加辺を許す逆構成は本文の証明による。

~~~sh
python3 computations/verify_nine_extension_graphs.py
python3 - <<'PY'
from itertools import permutations, product, combinations
assert __debug__
shifts = []
for row in permutations(range(4)):
    if any(i == v for i,v in enumerate(row)):
        continue
    if all(row[(i+d)%4] == (i+2*d)%4 for d in (-1,1)
           for i in range(4) if row[i] == (i+d)%4):
        shifts.append(row)
assert set(shifts) == {tuple((i+d)%4 for i in range(4)) for d in (1,2,3)}
Z = range(4)
for omit in (None,0,1,2,3):
    parts = [[(i,x) for x in Z if i or x != omit] for i in range(3)]
    links = {p: {} for P in parts for p in P}
    for t in product(*parts):
        for a,b,c in permutations(t):
            links[a].setdefault(b,{})[sum(v for i,v in t)%4] = c
    forced = set()
    for p,L in links.items():
        for i in Z:
            assert sum(i in row for row in L.values()) in (6,8)
            for a,row in L.items():
                if i not in row: continue
                b = row[i]
                for j in ((i-1)%4,(i+1)%4):
                    if j not in L[b]: continue
                    c = L[b][j]
                    forced.add(tuple(sorted((a,c))))
                    if i in L[c]:
                        assert L[a][(j+2)%4] == L[c][i]
    assert forced == {(a,b) for P in parts for a,b in combinations(P,2)
                      if (a[1]-b[1])%2}
    for a,b in combinations(parts[0],2):
        if (a[1]-b[1])%2 == 0: continue
        for i in Z:
            start = x = parts[1][0]
            cycle = []
            for p in [a,b]*4:
                cycle.append(x)
                x = links[p][x][i]
            assert x == start and set(cycle) == set(parts[1]+parts[2])
print('Additive triples and eight-cycles verified')
PY
~~~

## 二つの別証明からの抽出

次の抽出には節への参照や文の仮定も含む。二つの別証明だけで全入力が明示されたという保証はない。

```sh
PYTHONPATH=scripts python3 -P - <<'PY'
from replay_classification import review_plan
plan=review_plan(['cor:finite-axis-independent','cor:nine-extension-walsh'],True)
print(len(plan),sum(map(len,plan.values())))
assert plan['verify_nine_extension_graphs']==[['computations/verify_nine_extension_graphs.py']]
PY
```

数学版2438では440群442命令。局所四型の一群を除く439群は[照合済みの内部748群](reproduction.md)と命令が一致する。残る一群は上の検算で直接実行した。加法表示の独立検算はこの群数の外である。
