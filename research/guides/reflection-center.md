# 反転成分とWalsh成分の中心

[中心の変形](../../sections/walsh_center_deformations.tex)のうち、数値入力は節点の二つの貼合せと一本の接方向だけである。

```sh
python3 computations/verify_reflection_center_rank.py
python3 scripts/replay_classification.py --extended --only verify_reflection_center_rank --run build/reflection-center --bind-sources thm:reflection-center-invariants
```

出力先は未使用のディレクトリを指定する。すべて有理数の厳密演算である。
二束の貼合せを 2 と c とし、積の切断で 2c+t^8 と t を除く。
残りの六係数を引き戻した関係を使う。係数は c に関して高々一次なので、
c を 1 増やした差が厳密な微分を与える。双対数の定数段と一次段をこの順に並べ、
各始点で経路長 1 から 5 まで二段ともそれぞれ 4,10,20,35,56 語が残ることを検査する。
全始点の交換子核は、定数変形 3 と −2、一次変形 −2+ε の順に 6,10,8 次元となる。
最後の核の還元像は 8−5=3 次元である。有限次数計算の役割は交換子の階数と
その一次変化の検査であり、全次数の正則性は[曲線上の評価列](../../sections/elliptic_reversible_pencil.tex)による。

[全AS交叉](../../sections/reflection_period_separation.tex)の全点で三次元二次曲面の階数は3。
二つの不変因子の結論は鉛筆パラメータ上の開近傍に限る。
全交叉でのスキーム構造や各特別点の消滅次数には別の証明が要る。
