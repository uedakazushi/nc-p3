# 一素数での四窓の全次数認証

[主原稿](../../sections/residue_field_certificate.tex)。有理係数の16行16列の隣接切断（辞書式順）を入力する。True の場合だけ標数零での全次数の認証を与える。None はこの素数・この切断の選択では未判定を意味する。中心が五次元で最後の四本を使える場合だけを試す。

[順序付き二印](walsh-ordered-pair-rationality.md)の Python ブロックに続けて下記を同じファイル /tmp/test.py に保存し、リポジトリ直下で `PYTHONPATH=computations python3 -P /tmp/test.py` を実行する。下記だけでも最初の二例を実行できる。SymPy と python-flint が必要である。

原始化と隣接階数は有理数で行い、その後は素数を検査して nmod_mat の完全消去を使う。三箇所の各十次元の消去空間を外二文字の全16通りと組み合わせて四次交叉の余次元を計算する。Paths の行簡約を局所的に素体へ替え、四次中心の可換条件は長さ5で全て解く。四始点について商の次数13での消滅と次数11までの右ソクル消滅を含めて検査する。標本の成分や一般点での次元は用いない。

```python
import importlib.util as util
import math
from itertools import product
import sympy as sy
from flint import nmod, nmod_mat

def certificate(tensor, p):
    if not isinstance(p,int) or not 2<=p<2**31 or not sy.isprime(p):
        raise ValueError('Expected a prime below 2^31')
    T=sy.Matrix(tensor)
    if T.shape!=(16,16) or not all(x.is_Rational is True for x in T):
        raise ValueError('Expected a rational 16 by 16 matrix')
    den=math.lcm(*(int(x.q) for x in T))
    T=den*T
    content=math.gcd(*map(int,T))
    if not content:return None
    T=T.applyfunc(lambda x:x/content)
    spec=util.spec_from_file_location('local_paths','computations/finite_rank_recognition.py')
    fr=util.module_from_spec(spec)
    spec.loader.exec_module(fr)
    fr.ONE=nmod(1,p)
    def reduce(rows,size):
        rows=list(rows)
        M=nmod_mat(len(rows),size,p)
        for j,r in enumerate(rows):
            for h,x in r.items():M[j,h]=x
        H,d=M.rref()
        piv=[next(k for k in range(size) if H[j,k]) for j in range(d)]
        free=[k for k in range(size) if k not in piv]
        out={k:{j:fr.ONE} for j,k in enumerate(free)}
        for j,k in enumerate(piv):
            out[k]={a:-H[j,h] for a,h in enumerate(free) if H[j,h]}
        return free,out
    fr.reduction=reduce
    edges=[]
    for i in range(4):
        if T.rank()!=6:return None
        data=[int(x)%p for x in T]
        if nmod_mat(4,64,data,p).rank()!=4:return None
        H,d=nmod_mat(16,16,data,p).transpose().rref()
        if d!=6:return None
        edges.append([{b:H[j,b] for b in range(16) if H[j,b]} for j in range(d)])
        T=sy.Matrix(16,16,[T[64*(j%4)+j//4] for j in range(256)])
    for i in range(4):
        rows=[]
        for pos in range(3):
            M=nmod_mat(6,16,[r.get(j,0) for r in edges[(i+pos)%4] for j in range(16)],p)
            kernel,n=M.nullspace()
            if n!=10:return None
            for col in range(n):
                for a,b in product(range(4),repeat=2):
                    row=[0]*256
                    for j in range(16):
                        word=[a,b]
                        word[pos:pos]=divmod(j,4)
                        row[sum(u*4**(3-k) for k,u in enumerate(word))]=kernel[j,col]
                    rows.append(row)
        if nmod_mat(rows,p).rank()!=255:return None
    P=fr.Paths(edges)
    if not all(P.check(i,n) for i,n in enumerate([4,10,20,35,56],1)):return None
    C=P.center()
    if C is None:return None
    cut=fr.Paths(edges,[[c[i] for c in C[1:]] for i in range(4)])
    sizes=[sum(sum(a)==j for a in product(range(4),repeat=4)) for j in range(14)]
    if not all(cut.check(j,sizes[j]) for j in range(1,14)):return None
    if not cut.top_socle(12):return None
    return True

if __name__=='__main__':
    from verify_finite_rank_recognition import walsh_sample
    print('Walsh',certificate(walsh_sample(),65521))
    print('zero',certificate(sy.zeros(16),65521))
    if 'T' in globals():
        print('ordered pair',certificate(T,65521))
```

```text
Walsh True
zero None
ordered pair True
```
