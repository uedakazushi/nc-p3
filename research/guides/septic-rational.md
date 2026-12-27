# 双楕円七次曲線型の五座標と係数体

[証明](../../sections/septic_rational_chart.tex)と[八係数表示](../../sections/septic_complete_chart.tex)を参照。
有理数は整数または分数で指定する。実行環境は [requirements-symbolic.txt](../../requirements-symbolic.txt) に従う。
二つの表示は $pq\lambda\ne0$ を合わせて重複なく覆う。開部分の外でのAS判定や同型については八係数表示を使う。

## 再現

~~~sh
python3 computations/septic_rational.py
python3 -m unittest discover -s tests -p test_septic_rational.py
~~~

引数なしでは二行のそれぞれに、四窓の射影接次元65、四枠軌道の次元60、一辺の二枠での階数30、自由座標を加えた階数35または34を出す。最後の二数は代数閉包上と有理数上の最小周期である。
テストは記号計算でノルムと三混合式、一移動の等式を検算する。両型で二つずつ通常表示を作り、四次交叉の巡回で中山の符号も検査する。

## 有理数を入力する場合

~~~sh
python3 computations/septic_rational.py --plus 1 1 2 1 1
python3 computations/septic_rational.py --minus 0 1 2 0
python3 computations/septic_rational.py --ordered 1 1 0 1 3 2 1 1
python3 computations/septic_rational.py --plus 0 2 2 0 1
~~~

順に $(c,m,n,b,u)$、$(c,m,n,u)$、$(f,p,g,q,d,e,t,\lambda)$、純関係がある例を指定した。
最初の二点は上の二行に対応する。三番目は $+$ 型 $(1,1,9,5/3,1/3)$、$\kappa=1$、$\delta=9$。
四番目は $(x+S/2)(Y-R)$ が関係に入る。
八係数で $A=B=0$ なら表示を取る前に純関係の存在を返す。$pq\lambda=0$ はこのコマンドの対象外である。

型と自由座標を比較すれば代数閉包上の添字保持同型を判定できる。
任意の非零有理数を `--kappa` で指定でき、省略時は1。八係数の場合は自動的に決まる。
有理数上の比較では両者の $\kappa$ の比が平方かどうかも調べる。
`Septic.equivalent(other, rational=True)` で両条件を検査できる。
$\delta$ は規格化した後の行列式である。

## 行列の出力

~~~sh
python3 computations/septic_rational.py --minus 0 1 2 0 --kappa 3/2 --export edge
python3 computations/septic_rational.py --plus 1 1 2 1 1 --export window
python3 computations/septic_rational.py --plus 0 1 -1 0 1 --export graded1
python3 computations/septic_rational.py --plus 0 1 -1 0 1 --export graded2
~~~

JSONの一次元配列を出す。一辺と通常表示は16行6列の有理数の文字列を行順に並べたもので、各列が一つの関係である。
位置ごとの文字順は $R,S,h,x$ と $R,S,h,Y$、通常表示は両方とも前者とする。
四窓は交互の三辺から作った256成分の原始整数テンソルで、位置順の辞書式である。
二つの通常表示の出力には有理数上での周期1が必要である。
