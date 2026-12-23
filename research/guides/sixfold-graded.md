# 二つの中心印と六重交叉の全通常表示

[二中心印の分類](../../sections/central_marks.tex)で添字保持類を決め、
[全通常表示](../../sections/central_mark_fibres.tex)でその一類に戻る通常graded同型類を求める。
いずれも標数零の代数閉体上で考える。一移動は文字を位置 j から j+1 に送る。
行列には各文字の像を列として並べる。自己同型による一回の右twistが可能であることは、
一移動の代表を互いに可換に取れることと同値である。

## 反転型と原始四乗根上の交叉

`lem:central-exchange-shift` と `thm:central-exchange-fibres` を使う。
中心文字 t、もう一つの印 h、残る文字 x,y の順を取る。
非零補正 f を h,t の二次式とし、台は h の指数の集合で表す。
交換があるときは前後の係数を揃える。印の交換 K は位置 j ごとの補正を要する。
定数行列 M だけで一移動との交換関係を計算すると、二つの直線の識別や距離を誤る。

q = −1 で全三項がある場合、二直線の各内部は完全グラフである。
直線間に直接の辺はない。残りの二頂点は互いに隣接し、
それぞれ両直線の座標 2 と両直線の座標 −2 に接続する。
従って各直線から座標 ±2 以外の点を一つずつ取ると最短距離は4である。
その他の非零台では原稿の一つの出発点で全表示に達する。
零補正には[量子多項式の全逆像](../../sections/quantum_indexed.tex)と
[反復の最短距離](../../sections/ordinary_twist_graph.tex)を使う。

## 六重交叉の五類

[五軌道の表](../../sections/polynomial_common_orbits.tex)の一類を固定する。
各通常表示は、共通行列 P による一移動に対応する。
`thm:central-additive-fibres`、`thm:sixfold-graded-fibres` と
`cor:sixfold-shift-test` の約束は次の通り。

|類|文字順|非零の交換子を決める式|
|---|---|---|
|A|t,x,y,z|[z,x] = tx, [z,y] = −ty|
|B|t,x,y,z|[z,x] = t², [z,y] = tx|
|C|t,h,x,y|[y,x] = th|
|D|t,h,x,y|[y,x] = t²|
|O|固定した任意の順|全て可換|

C と D では五軌道の表で x,y,z と書いた三文字を h,x,y と読み替える。
両方の入力に同じ枠を使う。各ファイルは可逆行列 P の16成分を行優先で並べた
JSON 配列であり、整数または有理数の文字列を使う。二つの行列が指定した類の
射影群に入ることを調べてから、代数閉包上の通常同型を真偽値で返す。
任意の六関係から添字保持類と基底を決める操作は入力に先立って行う。

```sh
python3 -m unittest discover -s tests -p 'test_sixfold_graded.py'
workdir=$(mktemp -d)
printf '%s\n' '[0,1,0,0,1,0,0,0,0,0,0,-1,0,0,1,0]' > "$workdir/p.json"
printf '%s\n' '[0,2,0,0,1,0,0,0,0,0,0,-2,0,0,1,0]' > "$workdir/q.json"
python3 computations/sixfold_graded.py C "$workdir/p.json" "$workdir/q.json"
printf '%s\n' '[1,1,0,0,0,1,0,0,0,0,1,0,0,0,0,1]' > "$workdir/j.json"
printf '%s\n' '[1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1]' > "$workdir/i.json"
python3 computations/sixfold_graded.py O "$workdir/j.json" "$workdir/i.json"
```

C では `graded_isomorphic` が true となる。後半の二行二列の行列式は1と2で、
共役に必要な全体倍率はその平方が 1/2 となる。有理数上での共役とは異なる。
O では固有値が全て1でも非自明な単冪部分が残り、false となる。

必要な依存は `requirements.txt` の SymPy である。O の比較では一変数行列の
Smith 因子を全て使う。B の比較では未定なトーラス座標で係数行列と拡大行列の
Smith 因子を計算し、特殊化したときに階数が一致するかを見る。
C と D の比較では、線型解空間の上で行列式の平方が一つの二次式で
割り切れるかを調べる。重複因子がある場合にも同じ手順を使う。
