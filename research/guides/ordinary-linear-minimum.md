# 通常最高直線の一般射影の最小性

[本文](../../sections/ordinary_linear_minimum.tex)で、同じ二十六個の一次式で全ての通常軌道対の特殊化を判定する。
下界と一つの中心点への還元は[共通の射影](orbit-linear-centers.md)にある。
下界を特別な射影中心や別の表示には適用しない。添字保持類の判定には別の射影を使う。

## 再現

次の Python ブロックを /tmp/ordinary_min.py に保存しリポジトリ直下から
`PYTHONPATH=computations python3 -P /tmp/ordinary_min.py` を実行する。
Python 3.12.14（assert 有効）、SymPy 1.14.0、PATH 上に Singular 4.4.1 を使用。
加速用ライブラリの読込警告は計算結果に影響しない。
多重指数と原始法線は [共通関数](../../computations/verify_graded_orbit_samples.py)を用いる。

各平面内の半平面の境界を一つの重みに沿わせて両向きと両側の摂動を取る。
座標置換と包含で削った後、cases の添字は零始まりで、本文の第五行と第六行は出力順と逆。
各重みの基底は台の最初の対数微分を他の対数微分から引いて作る。
作用には微分記号への作用と行列式の逆指標を含める。
各出力行は指数と微分位置の組で指定し、台の外への係数が全て零の列を選ぶ。
二つの階数検査は有理数上で行う。ピボットは list に保存し、因子列を ncols で全走査し、
重複度と定数も含む積を元の多項式と比較してから非定数因子の全てで分岐する。
同じ親の下で定数倍だけが異なる因子は一度だけ扱う。次数制限や一般点への代入はない。
前半の出力は添字、空間次元、二つの階数検査の節点数である。
安定群が七次元以上の場合の有限性と、トーラスがない場合は本文の直接証明による。
最後の十行は軌道次元、代表次元の上界、接空間の二つの評価の差の最小値である。

```python
from verify_graded_orbit_samples import monomials, primitive, cross, dot
from itertools import combinations, product
from itertools import permutations
mult={tuple(i-1 for i in a[:3]):sum(i>0 for i in a)-1 for a in monomials(4) if max(a)!=4}
mult.pop((0,0,0))
planes= {primitive(n) for v,w in combinations(mult,2) if any(n:=cross(v,w))}
def canonical(P):
 return min(tuple(sorted(tuple(a[i] for i in perm) for a in P)) for perm in permutations(range(4)))
cases=set()
for n in planes:
 weights=[v for v in mult if not dot(n,v)]
 for v in weights:
  u=cross(n,v)
  for f,g in product((1,-1),repeat=2):
   pos=[w for w in weights if (f*dot(u,w),g*dot(v,w))>(0,0)]
   cases.add(canonical([x+(-sum(x),) for x in pos]))
cases=sorted([p for p in cases if all(not any(set(p)<{tuple(a[i] for i in b) for a in q} for b in permutations(range(4))) for q in cases if len(q)>len(p))])
assert len(planes)==61 and len(cases)==8

import sympy as s
def action(P):
 a=[]
 for b in P:
  inds=[i for i in range(4) if b[i]!=-1]
  for j in inds[1:]:a.append([(tuple(t+1-(l==k) for k,t in enumerate(b)),l,sign) for l,sign in [(j,1),(inds[0],-1)]])
 X=s.symbols('x1:'+str(len(a)+1))
 def derivative(u,v):
  col={}
  for x,row in zip(X,a):
   for b,j,c in row:
    def add(e,k,r):
     if r:col[e,k]=col.get((e,k),0)+c*x*r
    if b[v]:add(tuple(t+(u==i)-(v==i) for i,t in enumerate(b)),j,b[v])
    if j==v:add(b,u,1)
    if u==v:add(b,j,-1)
  return col
 A=[derivative(u,v) for u,v in product(range(4),repeat=2)]
 rows=sorted(set().union(*A))
 M=s.Matrix([[col.get(k,0) for col in A] for k in rows])
 M=M[[i for i in range(M.rows) if any(M.row(i))],:]
 rows=[k for k in rows if any(col.get(k,0)!=0 for col in A)]
 out=[i for i,(b,j) in enumerate(rows) if tuple(t+(j==k)-1 for k,t in enumerate(b)) not in P]
 grp=[j for j in range(16) if all(M[i,j]==0 for i in out)]
 return X,M,M[:,grp],M[out,:]

def literal(M):
 return ','.join(str(z).replace('**','^') for z in M)
import subprocess,re
code=r'''option(redSB);
proc piv(matrix A, ideal I, int want)
{
 int i,j,k,l,m,n,u,v,d,e;
 m=nrows(A);n=ncols(A);
 A=reduce(A,I);
 list bad;
 intvec take,skip;
 take[m]=0;skip[n]=0;
 poly a,b;
 for(k=1;k<=want;k++)
 {
  d=10000000;u=0;
  for(i=1;i<=m;i++)
  {
   if(take[i]==0){
   for(j=1;j<=n;j++)
   {
    if(skip[j]==0 && A[i,j]!=0){
    e=size(A[i,j])*100+deg(A[i,j]);
    if(e<d){d=e;u=i;v=j;}}}
   }
  }
  if(u==0){return(list(k-1,bad));}
  a=A[u,v];bad[size(bad)+1]=a;
  take[u]=1;skip[v]=1;
  for(i=1;i<=m;i++)
  {
   if(take[i]==0 && A[i,v]!=0){
   b=A[i,v];
   for(j=1;j<=n;j++)
   {
    if(skip[j]==0){
    A[i,j]=reduce(a*A[i,j]-b*A[u,j],I);}}
   }
  }
 }
 return(list(want,bad));
}
int calls;
proc testcase(ideal I, int d, int t)
{
 I=std(I);
 int r=dim(I);
 if(r<=t){return(1);}
 int j,i;
 calls++;
 list L=piv(B,I,r-t);
 if(L[1]<r-t){L=piv(F,I,d+1);if(L[1]<d+1){
 ERROR("unresolved");return(0);
}}
 list bad=L[2];
 list FF;poly cf;ideal fac;list all;int z,dup;poly part;
 for(j=1;j<=size(bad);j++)
 {
  if(deg(bad[j])>0)
  {
   FF=factorize(bad[j]);fac=FF[1];cf=1;
   for(i=1;i<=ncols(fac);i++){cf=cf*fac[i]^FF[2][i];}
   if(cf!=bad[j]){ERROR("factor product");}
   for(i=1;i<=ncols(fac);i++)
   {
    if(deg(fac[i])>0)
    {
     if(reduce(fac[i],I)==0){ERROR("factor");}
     part=fac[i]/leadcoef(fac[i]);dup=0;
     for(z=1;z<=size(all);z++){if(part==all[z]){dup=1;}}
     if(dup==0){all[size(all)+1]=part;}
    }
   }
  }
 }
 for(j=1;j<=size(all);j++)
 {
  if(testcase(I+ideal(all[j]),d,t)==0){return(0);}
 }
 return(1);
}
int t0,result0;
for(int d=10;d>=9;d--)
{
 calls=0;

 if(d==9){t0=1;}
 if(d==10){t0=3;}

 result0=testcase(ideal(0),d,t0);
 "rank",d,"bound",t0,"result",result0,calls;
}
exit;
'''

for k,P in enumerate(cases):
 X,M,B,_=action(P)
 inp='ring r=0,('+','.join(map(str,X))+'),dp;\n'
 for name,T in [('F',M),('B',B)]:
  T=T[[i for i in range(T.rows) if any(T.row(i))],:]
  inp+=f'matrix {name}[{T.rows}][{T.cols}]='+literal(T)+';\n'
 out=subprocess.run(['Singular','-q'],input=inp+code,text=True,
                    stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=True).stdout
 lines=re.findall(r'^rank (\d+) bound (\d+) result (\d+) (\d+)$',out,re.M)
 assert '?' not in out and [t[:3] for t in lines]==[('10','3','1'),('9','1','1')],out[-600:]
 print(k,len(X),[int(t[3]) for t in lines],flush=True)
from fractions import Fraction as F
def c(j):
 return max(F(j-4,15),F(j,30))
for d,t in [(15,9),(14,9),(13,9),(12,9),(11,8),(10,6),(9,4),(8,3),(7,3),(6,2)]:
 gap=min(d+l-15-max(1+d*c(l),(d+1)*c(l+1)) for l in range(17-t,17))
 assert gap>0
 print(d,t,gap)
```

```text
0 5 [3, 44]
1 4 [1, 7]
2 8 [115, 3304]
3 2 [0, 1]
4 3 [0, 3]
5 2 [0, 1]
6 4 [1, 13]
7 6 [7, 152]
15 9 32/15
14 9 2
13 9 4/3
12 9 2/3
11 8 1/5
10 6 2/15
9 4 1/3
8 3 2/5
7 3 2/15
6 2 2/5
```
