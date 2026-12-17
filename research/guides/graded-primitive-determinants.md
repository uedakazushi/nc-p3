# 原始行列式の全通常表示

[主原稿](../../sections/graded_primitive_determinants.tex)。[中山の全像](graded-spectral-atlas.md)の四曲線を扱う。リポジトリ直下で次の Python 3 を実行する。[三文字](spectral-pairs.md)と[定スペクトル](stationary-spectra.md)の出力から指数を取り、位数7、14、20、28については主原稿の指数表を使う。固定候補は原始根の交換を除いており、位数8、12、16の排除は主原稿の別証明による。

最後の確認では[対称鉛筆](symmetric-pencil.md)の重根で二母数がともに零の場合に、原始六乗根の指数で四次テンソルを展開し、第二文字による先頭の縮約を照合する。

```python
from pathlib import Path
from collections import Counter
from math import gcd
import re
guides=Path('research/guides')
def read(name):return (guides/(name+'.md')).read_text()
rows=re.findall(r'^remaining (\d+) \(([0-9, ]+)\)',read('stationary-spectra'),re.M)
fixed=[(int(n),tuple(map(int,r.split(',')))) for n,r in rows]
fixed.extend([(7,(0,1,2,4)),(14,(1,7,9,11)),(20,(1,9,13,17)),(28,(1,9,21,25))])
assert len(fixed)==36
for n,p in sorted(fixed):
    d=n//gcd(sum(p),n)
    if d>2:print('fixed',d,n,p)
rows=[list(map(int,r.split())) for r in read('spectral-pairs').splitlines() if re.fullmatch(r'\d+( \d+){9}',r)]
assert len(rows)==43
moving={}
for j,_,_,_,g,h,k,*_ in rows:
    if j in (7,8,36,37,42,43,3,19,21,29,30,34,35,38,39,40,41):continue
    moving[j]=(g+h-k)%72
assert len(moving)==26
for e in (18,54,24,48):
    print('moving',e,[j for j in moving if moving[j]==e])
# Coefficients are powers of l, primitive of order six.
W={}
for a,b in [('0013',0),('0103',3),('1003',0),('0122',0),('1022',3),
            ('0212',5),('1233',0),('1323',2),('1332',4)]:
    for _ in range(4):
        assert W.setdefault(a,b)==b
        a,b=a[1:]+a[0],(b+(1,1,5,3)[int(a[0])])%6
T={a[1:]:b for a,b in W.items() if a[0]=='1'}
assert len(T)==9
for a,b in [('003',0),('220',1),('332',4)]:
    for _ in range(3):
        assert T[a]==b
        a,b=a[1:]+a[0],(b+4)%6
print('double-root zero parameters',len(T),'terms, common rotation exponent 4')
```

```text
fixed 3 3 (0, 1, 1, 2)
fixed 4 4 (0, 0, 1, 2)
fixed 4 4 (0, 1, 1, 3)
fixed 4 4 (0, 1, 2, 2)
fixed 4 4 (1, 1, 2, 3)
fixed 3 6 (1, 1, 3, 5)
fixed 4 8 (1, 1, 3, 5)
fixed 4 8 (1, 1, 5, 7)
fixed 3 12 (1, 1, 5, 9)
fixed 4 16 (1, 1, 5, 13)
fixed 4 16 (1, 5, 9, 13)
moving 18 [5, 13, 17, 23]
moving 54 [4, 12, 18, 25]
moving 24 [27, 33]
moving 48 [28, 32]
double-root zero parameters 9 terms, common rotation exponent 4
```
