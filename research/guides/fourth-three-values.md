# 位数四の三固有値と三重根

[二つの成分計数](../../sections/graded_fourth_three_values.tex)と[三重根の消去](../../sections/quarter_triples.tex)に対応する。リポジトリ直下で実行する。

## 三固有値

整数群環で分解の逆数を二十四次まで展開する。十二個の多重集合ごとに三つの逆指標対の全十選択を使う。負の係数による排除だけであり、残る表示の存在と全次数AS性は原始行列式の定理を使う。

```sh
python3 - <<'PY'
from itertools import combinations_with_replacement
def positive(n, x, relations):
    history = [[1]+[0]*(n-1)]
    steps = [x, relations, [-a for a in x], [0]]
    for degree in range(1, 25):
        result = [0]*n
        for j, chars in enumerate(steps[:degree], 1):
            for i, m in enumerate(history[-j]):
                for a in chars:
                    result[(i+a) % n] += m if j % 2 else -m
        if min(result) < 0:
            return False
        history.append(result)
    return True
for x in combinations_with_replacement(range(4),4):
 if len(set(x))==3: print(x,[a for a in combinations_with_replacement(range(3),3) if positive(4,x,[i for j in a for i in (j,-j%4)])])
PY
```

```text
(0, 0, 1, 2) [(0, 1, 2)]
(0, 0, 1, 3) [(0, 1, 1)]
(0, 0, 2, 3) [(0, 1, 2)]
(0, 1, 1, 2) [(1, 1, 2)]
(0, 1, 1, 3) [(0, 1, 2)]
(0, 1, 2, 2) [(0, 1, 2)]
(0, 1, 3, 3) [(0, 1, 2)]
(0, 2, 2, 3) [(0, 1, 2)]
(0, 2, 3, 3) [(1, 1, 2)]
(1, 1, 2, 3) [(0, 1, 2)]
(1, 2, 2, 3) [(0, 1, 1)]
(1, 2, 3, 3) [(0, 1, 2)]
```

## 三重原始四乗根

まず `python3 computations/verify_quarter_triples.py` で従来の二つの消去と反対位置の核、群作用を確認する。この検査は奇数切断を含まない。下では Q(i,√2) で三つの行と q の二符号を全て用いる。もう一方の原始根には体の共役を適用する。奇数ブロックの右下は iQ で、左上を消去した後は iQ+PQ⁻¹Pᵗ である。P=I の跡零曲線では右から Q を掛け、全多項式環で i(l²+m²−i)I に一致することを確認する。訂正前の符号では 2I になる。m=0 での例外値は l²=i となる。対角変換 g の第四座標を決める u²=−i は最高の倍率による独立の式である。

```sh
python3 - <<'PY'
from itertools import product
from sympy import I, Matrix, eye, sqrt, simplify
pairs = [''.join(p) for p in product('0123', repeat=2)]
even, odd = [[p for p in pairs if p.count('3') % 2 == k] for k in (0,1)]
for case, sign in product(range(3), (1,-1)):
    P = Matrix([[0,1],[I,0]])
    Q = Matrix([[0,I*sign],[I*sign,0]])
    if case == 0:
        W = dict(zip('0212 0122 1022 1112 0001'.split(),[1,-I,1,1,1]))
    if case == 1:
        W = dict(zip('0222 0112 0121 0211 0001'.split(),[1,1,-1,1,1]))
    if case == 2:
        W = dict(zip('0222 0012 0021 0102 1112'.split(),[1,I,-1,-I,I]))
        P,Q = eye(2),sign*(1+I)*eye(2)/sqrt(2)
    for a,b in product(range(2), repeat=2):
        W[f'{a}{b}33'] = P[a,b]
        W[f'{a}3{b}3'] = Q[a,b]
    for w,c in list(W.items()):
        for j in range(4):
            c *= I if w[-1]=='3' else -I
            w = w[-1]+w[:-1]
            assert simplify(W.setdefault(w,c)-c)==0
    def cut(rows,cols=even):
        return Matrix([[W.get(r+s,0) for s in cols] for r in rows])
    assert (cut(even).rank(),cut(odd,odd).rank(),cut(['20','21','22']).rank())==(4,2,3)
    assert Matrix([[w.count(s) for s in '0123'] for w,c in W.items() if c]).rank()==4
print('PASS: six presentations, both cuts, evaluation and character ranks')
from sympy import symbols, expand
l,m = symbols('l m')
Q = Matrix([[l,m],[m,-l]])
assert (I*Q**2+eye(2)-I*(l*l+m*m-I)*eye(2)).applyfunc(expand)==Matrix.zeros(2)
assert (I*Q**2+eye(2)).subs({l:(1-I)/sqrt(2),m:0}).applyfunc(expand)==2*eye(2)
print('PASS: conic Schur complement and opposite-sign negative control')
PY
```

```text
PASS: six presentations, both cuts, evaluation and character ranks
PASS: conic Schur complement and opposite-sign negative control
```
