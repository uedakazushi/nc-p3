# 原始四乗根の通常像を両符号で検算する

[主原稿の通常像](../../sections/hesse_image_component.tex)の H, I, C, W が対象。
[依存台帳](../BASELINE.md)記載の各選択点を使う。
内部一括再生とは別に、固定 as4 の通常側三本を末尾まで実行し、
同じ実装からテンソルをメモリ中で取り出して添字付き側に渡した。
Python 3.12.14、SymPy 1.14.0、python-flint 0.9.0 で次の値を確認した。

|族|隣接二階数|対向下界|アフィン接上界|アフィン軌道下界|左台の四層|四次中心方程式の階数|
|---|---|---|---|---|---|---|
|H|6,6|12|76|61|(11,11,12), 空, 空, 点|135|
|I|6,6|12|76|61|(13,13,13,14), (2,1), 空, 空|135|
|C|6,6|8|75|61|(6,5,6), 空, 空, 点|対象外|
|W|6,6|12|68|60|対象外|対象外|

括弧は有限性検査で返る Gröbner 基底の次数列で、台の点数や長さを表さない。
いずれも 97 を法とし、虚数単位を 22 と 75 に送った二通りについて同じ値。
H と I の他の代数的パラメータは台帳記載の剰余値に固定する。
W の中心元と Ore 表示の検査は別途有理数体に虚数単位を添加した体で共役も含めて行う。
標数零の平坦な持上げ、選択点の全次数 AS、通常側の既約性と同型係数には本文の仮定と証明を要する。
この再生だけから台の被約性や全パラメータでの階数一定性は出ない。

## 読取り専用の入力

nc-p3 のルートで実行する。実査には固定コミットのファイル取得を用いた。
同じコミットを含む手元の読取り可能な as4 を AS4 で指定する場合、次のように取り出せる。
[検証記録](../validation.json)の as4_primitive_replay に、三つの証明出典、
[有理 I 点](as4-rational-jet.md)も含む十一本ずつの外部コードと内部コードの Git blob を固定した。

```bash
set -eu
tmp=$(mktemp -d)
python3 - "$AS4" "$tmp" <<'PYTHON'
import json,subprocess,sys
from pathlib import Path
m=json.load(open('research/validation.json'))['as4_primitive_replay']
for f,sha in m['blobs'].items():
 ref=m['commit']+':'+f
 cmd=['git','-C',sys.argv[1]]
 if subprocess.check_output(cmd+['rev-parse',ref],text=True).strip()!=sha:
  raise ValueError(f)
 if f.endswith('.py'):
  p=Path(sys.argv[2])/f
  p.parent.mkdir(exist_ok=True,parents=True)
  p.write_bytes(subprocess.check_output(cmd+['cat-file','blob',ref]))
PYTHON
```

## 接続と再生

H は二つの通常接空間の計算に渡る直前の値を捕捉する。
I は正符号の関数と、その指定素点だけをメモリ上で替えた関数を使用する。
W は標数零での共役と、元のテンソルからの二つの剰余写像を分けている。

```bash
cat >"$tmp/bridge.py" <<'PYTHON'
import sys
from pathlib import Path
import sympy as sp
import verify_moduli_primitive_cyclic_contraction as H
import verify_moduli_quarter_first_component as I
import verify_moduli_primitive_length_two as CW
from verify_external_finite_window import certificate
from verify_external_graded_image import central_potential
from verify_external_finite_window import linear_certificate
from verify_external_quartic_center import certificate as quartic

def check(name,i,v):
 assert i in (22,75)
 if name in ("H","I"):
  h=quartic(dict(prime=97,tensor=[int(x)%97 for x in v]))
  assert h["central_equation_rank"]==135
 r=certificate(dict(prime=97,tensor=[int(x)%97 for x in v]))
 ch=r['finite_left_point_support']
 out=[None if c['empty'] else c.get('groebner_degrees',[]) for c in ch]
 print(name,i,r['adjacent_ranks'],r['opposite_rank_lower_bound'],
       r['affine_tangent_dimension_upper_bound'],r['affine_orbit_dimension_lower_bound'],out,flush=True)
 assert r['adjacent_ranks']==[6,6] and r['affine_orbit_dimension_lower_bound']==61
 assert r['opposite_rank_lower_bound']==(8 if name=='C' else 12)
 assert r['affine_tangent_dimension_upper_bound']==(75 if name=='C' else 76)
 if name=='I':assert out==[[13,13,13,14],[2,1],None,None]
 else:
  assert out[0] and out[1:]==[None,None,[]]
  if name=='C':assert out[0]==[6,5,6]
  if name=="H":assert out[0]==[11,11,12]

assert __debug__
seen=[]
def capture(frame,event,arg):
 if event=='call' and frame.f_code==H.theta_ranks.__code__:
  t=frame.f_back.f_locals
  if frame.f_back.f_code==H.tangent.__code__:
   seen.append((int(t['i']),t['tensor']))
sys.setprofile(capture)
try:H.tangent()
finally:sys.setprofile(None)
assert [i for i,v in seen]==[22,75]
for i,v in seen:check('H',i,v.to_Matrix())
for i in (22,75):
 if i==22:top=I.smooth_point()
 else:
  src=Path(I.__file__).read_text()
  assert src.count('    i=22\n')==1
  ctx={'__name__':'negative_quarter'}
  exec(src.replace('    i=22\n','    i=75\n'),ctx)
  top=ctx['smooth_point']()
 check('I',i,top.to_Matrix())
 c=CW.top('C',1,sp.Integer(3),2)
 def res(x):
  v=sp.cancel(x.xreplace({sp.I:sp.Integer(i)}))
  assert v.is_Rational
  return int(sp.numer(v))*pow(int(sp.denom(v)),-1,97)%97
 check('C',i,[res(x) for x in c])
 w=CW.top("W",0,0,0)
 u=sp.I if i==22 else -sp.I
 if i==75:w=w.conjugate()
 o=central_potential(dict(relations=w.T.rref()[0][:6,:].tolist(),
  automorphism=sp.diag(u,1,-u,u).tolist(),central_index=1,ore_index=3))
 assert o["central_PBW_linear_matrix_zero"] and o["derivation_divergence"]==0
 r=linear_certificate(dict(prime=97,tensor=[res(x) for x in CW.top("W",0,0,0)]))
 assert r["adjacent_ranks"]==[6,6] and r["opposite_rank_lower_bound"]==12
 assert r["affine_tangent_dimension_upper_bound"]==68
 assert r["affine_orbit_dimension_lower_bound"]==60
 print("W",i,68,60,"central PBW over Q(i)",flush=True)
PYTHON
set -eu
export PYTHONPATH="$tmp/code:$PWD/computations"
unset PYTHONOPTIMIZE
python3 -B -P -c 'import sys,sympy,flint;print(sys.version,sympy.__version__,flint.__version__)'
python3 -B -P - "$tmp" <<'PY'
import json,sys,subprocess
from pathlib import Path
m=json.load(open('research/validation.json'))['as4_primitive_replay']
for key,root in [('blobs',Path(sys.argv[1])),('indexed_blobs',Path('.'))]:
 for path,sha in m[key].items():
  if path.endswith('.py'):
   assert subprocess.check_output(['git','hash-object',root/path],text=True).strip()==sha
for f in m['entry_points']:
 subprocess.run([sys.executable,'-B','-P',Path(sys.argv[1])/f],check=True)
PY
python3 -B -P "$tmp/bridge.py"
```
