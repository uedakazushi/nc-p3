# 楕円八次被覆型と30節点四次三様体型の中心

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

## 全次数での判定

[二次双対の行列表示](../../sections/reflection_matrix_detection.tex)で次の範囲を扱う。

- 反対階数8で整、節点環状、二枝・三枝加法型の鉛筆では、二次双対の全経路を検出できる。四次中心は非自明二捩れで5次元、その他は3次元である。四枝加法型・非被約型にはこの検出を適用しない。
- 楕円八次被覆型と30節点四次三様体型の全AS交叉では曲線は整または節点環状である。上の節点の一次計算を使わず、第二束を動かして全点で一次性を確認できる。
- 頂点直線の逆像は滑らかな曲線の二捩れ商、一節点曲線、または二直線の環である。したがって四次分岐式の頂点直線への制限は零でない。
- [被約な二成分の和の完備局所環](../../sections/reflection_clean_intersection.tex)で次数ごとの交換子の対角形を得る。四辺有限なら[全階数スキーム](../../sections/reflection_local_equations.tex)でも成立する。他の成分を含む全体への延長は別問題である。

```sh
python3 scripts/replay_classification.py --extended --only verify_reflection_center_rank --bind-sources --run build/center-rank thm:reflection-all-center-factors
```

これは既存の節点例との照合である。新しい全次数の証明は、評価核の単純性と二つの多重次数によるEuler数の比較、双対数上の束の復元、二単純の分岐の排除を使う。

## 中心から反転所属を逆判定する

対象は30節点四次三様体型に属する標準AS点とする。中心の次数は長さを4で割る。
[滑らかな逆像](../../sections/walsh_smooth_conic_converse.tex)と[節点の貼合せ](../../sections/walsh_conic_converse.tex)を使う。

1. 一次中心の対称二乗から二次中心への乗法の核を取る。核が一次元で、その生成二次式の階数が3のときだけ次へ進む。
2. 四辺有限ならこの時点で反転所属である。一般には二次中心で一次積の外の元を取り、その平方を一次積とこの元の一次式で表示して平方完成する。分岐四次式を頂点直線に制限し、零多項式でなければ反転に属する。重根は許す。
3. 頂点逆像が滑らかなら滑らかな楕円鉛筆である。特異なら、その上の薄い単純を数え、本文の六行の表で曲線型を得る。

[一辺の判定](../../sections/reflection_edge_rank.tex)は定義域が広く、逆判定の節点部分の証明でも使う。
独立な判定の再実行は次の通りで、数値例だけから全交叉の必要十分性は得られない。

```sh
python3 computations/verify_reflection_edge_rank.py
python3 computations/verify_curve_graph_pure_pair.py
python3 computations/verify_walsh_transverse.py
```
