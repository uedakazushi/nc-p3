# 楕円四成分の一辺を復元する

[原稿](../../sections/elliptic_inverse.tex)の一辺の逆判定を、二つの最小定義体上で実行する。[通常代表と開座標](elliptic-charts.md)と同じく SymPy と python-flint を用いる。入力にAS性を仮定しない。否定はこの四成分に属さないことだけを表す。

## 一つの六平面

```sh
work=$(mktemp -d)
python3 computations/elliptic_charts.py 3 2 1 0 --sign -1 --export edge > "$work/three.json"
python3 computations/elliptic_inverse.py "$work/three.json" --matrices
```

入力 JSON には `order` と `edge` を与える。前者の3は Q に原始三乗根を添加した体、4は虚数単位を添加した体を指定する。異なる位数の対にはこの体上の点がない。後者は16行6列で、各成分は有理数または基底 1,Q の有理係数の組である。ここで Q は `order` の指定による虚部正の根である。各列が一関係で第一位置の添字を先にして行優先に並べる。入力側の符号や分裂型の記述は使わない。

`member` が真なら `parameters` に通常代表の三係数、`values` に冪を法として比較する値が並ぶ。`--matrices` で代表から入力へ写す二枠を返す。両位置を同じ基底で読んで全辺に反復できるときだけ `ordinary` が真となり、一移動 `shift` と、行列を指定した場合には中山行列を得る。

## 二入力の比較

```sh
work=$(mktemp -d)
for val in 0 2 8 3
do
  python3 computations/elliptic_charts.py 4 1 5 "$val" --export edge > "$work/$val.json"
done
python3 computations/elliptic_inverse.py "$work/2.json" "$work/0.json"
python3 computations/elliptic_inverse.py "$work/2.json" "$work/8.json" --matrices
python3 computations/elliptic_inverse.py "$work/2.json" "$work/3.json"
```

`geometric` は代数閉包上の添字保持同型。同じ係数体のとき `indexed` はその体上の添字保持同型、両方で通常反復が可能なら `graded` はその体上の通常同型を表す。最初の対は分裂型が異なる。中央は三判定とも真で、二枠に加え通常同型の行列も返す。最後は幾何的に同型で、係数体上の二判定はともに偽になる。

## 表と作用の検算

```sh
python3 computations/verify_elliptic_inverse.py
python3 -m unittest discover -s tests -p 'test_elliptic_*.py'
```

十五個の最大小行列式を、まず係数で展開し、別に元の三関係と中心交換子を35点で評価して得た四次式空間と比較する。評価行列の可逆性を検査する。二組の符号、分裂と非分裂の全六軌道で、原稿中の三次式と一次関係の表、特別な直線の復元、独立な二枠と関係の基底変更、通常反復の各指数での巡回式を調べる。三文字商の三次交叉を欠く例は、最初の次元と中心直線だけでは判定できない。実装は通常代表からの再構成と最後の六平面の一致まで課す。
