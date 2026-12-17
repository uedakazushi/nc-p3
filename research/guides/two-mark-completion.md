# 許容二印と四次の補完核

[被約二十点](reduced-edge-rigidity.md)に加え、他の点が非被約でも許容組があれば[五関係の比較](infinitesimal-edge-rigidity.md)で四次経路次元は35となる。

[線型補完](../../sections/finite_two_simple_marks.tex)では位置0,1の G,Q を固定し、
残り二組のスカラーを左上で消す。四変数は F の q での右下ブロックである。
全81式の残り44列が独立になる理由は本文の共通像の補題と既約性である。
検算後半では数値の選択によらず第一行・第一列と右下ブロックの式を確認する。

[三割線の重なり](../../sections/finite_two_mark_overlap.tex)の (3),(4) を前半で検査する。
a,b,c,d,n,u,o,v は八固有値、S,E は二つの非対角成分、G,H,I,F は四倍率。
有理数上の多項式に n,o の逆数を加える。主元の非零性にはさらに四倍率と四つの固有値差の非零性を使う。
S,E の零も許し、(5) を課す前に三角性が成立する。
X,Y の16列中7列と Z,T の16列中5列を解ける。他の Z,T の列は現れない。
従って X,Y の射影は次元9以下で、補完核の単射から残りの二組は一意である。
底次元16を戻しても25以下で二印付きAS成分の必要次元26に届かない。
この計算は任意の二印がこの標準形を持つことまでは意味しない。

下を /tmp/completion.py とし、SymPy を使える環境で python3 -P /tmp/completion.py を実行する。

```python
from itertools import product
from sympy import Matrix,eye,symbols,zeros,cancel,diag
a,b,c,d,n,u,o,v,S,E,G,H,I,F=symbols("a b c d n u o v S E G H I F")
e,w=eye(2).columnspace()
p,h,q,r=Matrix([a-c,S]),(d-b)*w,(n-u)*e,Matrix([E,o-v])
A,B,C,D=c*eye(2)+e*p.T,b*eye(2)+w*h.T,u*eye(2)+e*q.T,v*eye(2)+w*r.T
g,y,i,f=G*e*h.T,H*w*w.T,I*e*r.T,F*q*p.T
j,m,k,l=-a/o*i,-d/n*g,-d/o*y.T,-a/n*f.T
def triple(name,base,P,Q):
    L=[diag(0,base)]
    for idx in (1,2):
        R=Matrix(2,2,lambda b,c:symbols(f'{name}{idx}{b+1}{c+1}'))
        L.append(zeros(1,1).row_join(P[idx-1,:]).col_join(Q[:,idx-1].row_join(R)))
    return L
X,Y,Z,T=[triple(*row) for row in [('X',A,g,y),('Y',C,j,k),('Z',B,f,i),('T',D,l,m)]]
eq={}
for pos in product(range(3),repeat=4):
    if pos.count(0)!=1:continue
    x0,y0,z0,t0=pos
    M,N,Q,R=X[x0],Z[z0],Y[y0],T[t0]
    key=str(pos.index(0)+1)+''.join(str(idx) for idx in pos if idx)
    eq[key]=((M*N-N*M)[y0,t0]+(Q*R-R*Q)[x0,z0]).expand()
rows='3112 3212 4112 4122 2111 1211 1221 3121 2112 1121 3221 4221'.split()
cols=symbols("Y111 Y121 Y112 Y212 Z121 Y211 Z221 T112 Z122 T122 X221 Y221")
M=Matrix([eq[t] for t in rows]).jacobian(cols)
P,Q,R,L=a-c,d-b,n-u,o-v
x,y,z=a/o,d/n,d/o
piv=[-G*Q*y,-G*Q*y,L,L,G*Q,F*P*R*x*y/z,-P,H*z,G*Q,-I*L*x,-Q,-L]
for i,t in enumerate(rows):
    assert cancel(M[i,i]-piv[i])==0,(t,M[i,i])
    assert all(cancel(M[i,j])==0 for j in range(i+1,12)),t
    assert not any(str(v)[0] in 'ZT' and v not in cols for v in eq[t].free_symbols)
print('PASS 12 triangular pivots, no other Z or T')
# Independent 81 by 48 system. The q-index is 0, every upper left entry is 0.
def free(name):
    return Matrix(2,2,lambda i,j:symbols(name+str(i)+str(j)))
A,C,g,h,j,k=map(free,['A','C','g','h','j','k'])
X=triple('X',A,g,h)
Y=triple('Y',C,j,k)
def unknown(s):
    return [Matrix(3,3,lambda i,j: symbols(f'{s}{n}{i}{j}') if i or j else 0)
            for n in range(3)]
Z,T=unknown('Z'),unknown('T')
R=range(3)
def entry(a,b,c,d):
    return ((X[a]*Z[c]-Z[c]*X[a])[b,d]+(Y[b]*T[d]-T[d]*Y[b])[a,c]).expand()
def block(indices):
    return Matrix(2,2,lambda i,j:entry(*indices(i+1,j+1)))
def column(indices):
    return Matrix([entry(*indices(n)) for n in [1,2]])
def check(M):
    assert M.applyfunc(lambda f:f.expand()).is_zero_matrix
check(column(lambda d:(0,0,0,d))+(Z[0][0,1:]*A).T)
check(column(lambda c:(0,0,c,0))+(T[0][0,1:]*C).T)
for L in [Z[0],T[0]]:L[0,1:]=zeros(1,2)
u,v=T[0][1:,0],Z[0][1:,0]
check(column(lambda a:(a,0,0,0))-C*u-g*v)
check(column(lambda b:(0,b,0,0))-j*u-A*v)
for L in [Z[0],T[0]]:L[1:,0]=zeros(2,1)
check(block(lambda a,b:(a,b,0,0))+(Z[0][1:,1:]*h+k.T*T[0][1:,1:].T).T)
Z,T=unknown('Z'),unknown('T')
cols=list(Z[0][1:,1:])+list(Z[0][0,1:])+list(Z[0][1:,0])
cols.extend(v for M in Z[1:]+T for v in M if v!=0)
L=Matrix([entry(*r) for r in product(R,repeat=4)]).jacobian(cols)
assert L.shape==(81,48) and len(set(cols))==48
print('PASS first rows, first columns, normal blocks, 81 by 48')
```

```text
PASS 12 triangular pivots, no other Z or T
PASS first rows, first columns, normal blocks, 81 by 48
```
