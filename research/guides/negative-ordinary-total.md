# 二捩れ点付き楕円四次型の通常像閉包の全点判定

[主原稿](../../sections/negative_ordinary_total.tex) の二零表示を照合する。
以下を /tmp/qc25.py に保存し、ルートから PYTHONPATH=computations python3 -P /tmp/qc25.py で実行する。

体は有理数体に虚数単位と各不定元を添加したもの。前半は x=r=0, y=s=1 で、右下を階数2から
決め、総文字1の64語を捻る。det X≠0 以外の分母を要しない。次の二変換での ex は虚数単位の
指数を全体、続いて各位置の文字1,2,3の順に与える。文字0は指数0とする。m−n の平方根を選び、
第一の変換で各高位文字にその逆数を、全体に m−n を掛ける。台では高位文字数は常に偶数。
従って各恒等式は m−n≠0 の全域で有効である。台番号については十六成分の零条件から同じ台に
なる各場合の一例で番号を照合する。末尾では記号 t が本文の s を表す。
閉軌道性、トーラス飽和の極限、量子点を含む高対称切片の証明は主原稿による。

~~~python
from itertools import product,combinations
from verify_parallel_invertible_rectangles import completed,s,K,bit,candidates
a,b,c,d,m,n,x,y,r,t=s.symbols('a b c d m n x y r t')
X=s.Matrix([[a,b],[c,d]])
U=s.eye(2)
V=s.Matrix([[0,1],[1,1]])
M=X.row_join(U).col_join(V.row_join(V*X.inv()*U))
N=s.Matrix([0,1,1,1])*s.Matrix([[1,1,0,1]])
R=completed(76,-1,1,1,d,c,-a,-b)
for i,j,k,l in product(K,repeat=4):
    w=(i^1,j^1,k^1,l)
    v=0
    if i^j^k^l==1:
        h=i^j
        v=[M,M.T,N,N.T][h][i,k]
        e=sum((u>>1)*(z&1) for u,z in combinations((i,j,k,l),2))
        v*=(-1)**(e+1+(w[0]==3)+(w[2]>=2)+(l!=0))
    assert s.cancel(v-R.get(w,0))==0
print('256 coefficients in the sparse rectangle: PASS')
def rect(p,q):return completed(76,-1,1,1,p,1,1,q)
base=rect(m,n)
for rot,F,target,ex in [
 (0,lambda j,i:i^[2,3,2,3][j],rect(1-n,1-m),[2,1,0,3,1,2,3,3,2,3,1,2,3]),
 (1,lambda j,i:i^int((i>>1)==int(j>=2)),rect(n,m),[2,0,0,2,0,0,0,2,0,0,2,0,2])]:
    for w in product(K,repeat=4):
        k=tuple(F(j,w[(j+rot)%4]) for j in K)
        h=sum(i>=2 for i in k)
        v=base.get(w,0)
        if v:
            assert h%2==0
            v*=s.I**(ex[0]+sum(ex[3*j+i] for j,i in enumerate(k) if i))
            if not rot:v*=(m-n)**(1-h//2)
        assert s.cancel(v-target.get(k,0))==0
for A,B,idx in [(2,3,85),(1,3,82)]:
    assert sum(bit(w) for w,v in rect(A,B).items() if v)!=0
    assert sum(bit(w) for w,v in rect(A,B).items() if v)==candidates(1)[idx]
print('Two changes of frame, supports 85 and 82: PASS')
P=y*a+x*d
Q=r*b+t*c
for f in [r*t*P-Q,P-x*y*Q]:
 assert s.Poly(f).is_irreducible
 assert f.subs({x:y,y:x,r:t,t:r,a:d,d:a,b:c,c:b},simultaneous=True).expand()==f.expand()
 assert f.subs({r:t,t:r,b:c,c:b},simultaneous=True).expand()==f.expand()
print('Two primitive equations and the index changes: PASS')
~~~

~~~text
256 coefficients in the sparse rectangle: PASS
Two changes of frame, supports 85 and 82: PASS
Two primitive equations and the index changes: PASS
~~~
