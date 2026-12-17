# 全入力判定の階数証明書

[主原稿](../../sections/rank_branch_certificate.tex)。[判定コード](../../computations/finite_rank_recognition.py)の通常出力では、正次元というだけではASの真偽は分からない。AS真偽値のモードを使い、窓外の文字列を真として扱わない。有限側の空リストは窓内の非ASである。グラフ情報はAS真偽値と独立に読む。主原稿での共通因子の核公式はコードの多変数GCDと同値な独立検査である。

リポジトリ直下で以下を一時ファイルに保存し、Python 3、SymPy、python-flint の環境から `PYTHONPATH=computations python3 -P /tmp/qc96.py`（保存先に応じて変更）を実行する。十入力の全巡回移動について有理数で検査し、三つの一軸例で反転も比較する。末尾は主列の保存が必要な理由を示す二行の例と次数の上界。全素数での分類は扱わない。

```python
from itertools import product
import finite_rank_recognition as f
from verify_finite_rank_recognition import binary_sample, change, nodal, walsh_sample, symmetric_sample
from verify_positive_rank_recognition import skew, singular_extension
from flint import fmpq_mat
s,I=f.sp,f.I
def degree(fs):
    fs=[g for g in fs if g]
    if not fs: return None
    ix={w:i for i,w in enumerate(f.monomials(7))}
    mat=fmpq_mat(120*(len(fs)-1),20*len(fs))
    for i,g in enumerate(fs[1:],1):
        for j,w in enumerate(f.monomials(3)):
            for h,k,sign in [(g,0,1),(fs[0],i,-1)]:
                for u,c in h.items():
                    mat[120*(i-1)+ix[tuple(sorted(w+u))],20*k+j]=sign*c
    return [0,1,4,10,20].index(mat.ncols()-mat.rank())
for e in range(5):
    assert degree([{(0,)*4:1},{(0,)*e+(1,)*(4-e):1}])==e
assert degree([{},{}]) is None
q=[[2,3,5,7],[1,1,11,13],[1,1,1,17],[1]*4]
a=[[1]*4 for _ in I]
b=[row[:] for row in a]
b[0][1]=2
m=s.Matrix(16,6,lambda i,j:(j+1)**(i//4+i%4))
for name,t,expected in [('zero',s.zeros(16),'outside-X'),('six',m*m.T,'outside-X'),
  ('failed',singular_extension(),False),('polynomial',skew(a),True),
  ('surface',skew(b),True),('curve',skew(q),True),('binary',binary_sample(True),False),
  ('B',symmetric_sample(),True),('BW',nodal(-2),True),('W',walsh_sample(),True)]:
    w=change(t)*s.Rational(-3,7)
    answers=[]
    for shift in I:
        v=s.Matrix(16,16,[w[4*j+k,4*l+i] for i,j,k,l in product(I,repeat=4)])
        w=v
        out=f.recognize(w)
        profile=f.recognize(w,profile=True)
        assert f.recognize(w,as_only=True)==expected
        if isinstance(profile,dict):
            forms=f.maximal_minors([f.sparse(c) for c in w.columnspace()])
            assert degree(forms)==(None if profile['dimension']==3 else profile.get('surface_degree',0))
        answers.append((out,profile))
    assert all(z==answers[0] for z in answers)
    print(name,*answers[0],flush=True)
from verify_finite_axis_forms import main
main()
assert 36*4*sum(5*4**i for i in range(1,13)) < 2**34
# One descending choice of word representatives and its exceptional prime.
M=s.Matrix([[2,0,4,1],[0,3,5,0]])
J=M.rref()[1]
B=M[:,list(J)]
D=abs(B.det())
Q=B.inv()*M
for p in (2,3,5,7,11):
    R=s.polys.matrices.DomainMatrix.from_Matrix(M).convert_to(s.GF(p))
    A,P=R.rref()
    assert (J==P)==(D%p!=0)
    if D%p:
        assert A==s.polys.matrices.DomainMatrix.from_Matrix(D*Q).convert_to(s.GF(p)).scalarmul(s.GF(p)(pow(int(D),-1,p)))
print('pivot primes',D,'degree budget',36*4*sum(5*4**i for i in range(1,13)))
```

```text
zero outside-X outside-X
six outside-X outside-X
failed positive-dimensional failed-point-fibers
polynomial positive-dimensional {'dimension': 3}
surface positive-dimensional {'dimension': 2, 'surface_degree': 2}
curve positive-dimensional {'dimension': 1, 'degree': 6, 'arithmetic_genus': 3, 'finite_defect': 0}
binary [] {'dimension': 0, 'length': 20}
B ['B'] {'dimension': 0, 'length': 20}
BW ['B', 'W'] {'dimension': 0, 'length': 20}
W ['W'] {'dimension': 0, 'length': 20}
10 (6, 10) []
9 (6, 8) []
10 (10, 10) ['W']
pivot primes 6 degree budget 16106126400
```
