# 30節点四次三様体型の単純分岐

[本文](../../sections/double_site_walsh.tex)では[長さ二の印](double-discriminant.md)で得た因子を使う。
三つの反射は同じ有理二次形式と同じ平方根を使う。第一の反射点だけで所属・商次元も調べる。

```sh
python3 computations/verify_double_site_walsh.py
```

- 分母、Hessian、二次形式の等式は有理数上。平方根の二乗は 1009 で単元で、二つの根の小さい代表を使用。verify_double_site_divisor の復元と射影座標環を使い、冪基底と特性多項式の全因数を検査する。単因子次数は (1,1,2,3,11), (1,17), (18)。
- verify_two_mark_dominance の法を一時的に 1009 に変更。二つの巡回列の各 Jacobian 階数は 6、反対階数は 16。行列式 899 と 296、最後の二次式の階数 5 を確認する。NumPy は符号付き 64 ビット整数で、最長の二行二列五因子積でも絶対値は 16×1009^5 以下。四位置の基底変換は一位置ごとに還元し、縮約和もこの範囲内。
- finite_rank_recognition の Paths では係数と行列を FLINT の nmod と nmod_mat に替える。長さ 5 までの経路空間から中心の基底を作り、最初を除く四元で切る。各始点で長さ 13 までの商次元を照合する。標数零への持上げには Walsh 所属からの経路次元下界と中心の一定階数を先に使う。
- 全次数の結論は本文の自由加群の上下界と剰余基底の補題に依存する。分解群と最小周期の結論は因子の幾何学的一般点についてのもの。

独立した出力照合用に、未使用の保存先を指定する。

```sh
python3 scripts/replay_classification.py --extended --only verify_double_site_walsh --run build/walsh-branch --bind-sources thm:double-walsh-decomposition cor:double-walsh-period
```
