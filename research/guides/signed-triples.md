# 三重符号の補方向と四位置の照合

[高次](../../sections/graded_signed_high.tex)と[二次](../../sections/graded_signed_low.tex)の消去を再現する。
体は有理数体上の多項式とその局所化である。指定した文字の巡回で全ての係数を作る。
以下の前半は二条件のうち偶数切断の計算で、五行間のSchur補、残りの三行、純四次に戻す項を順に表示する。
四次と三次では最初の行列を零にし、残り三行のうち 21 が非零で、他の二行がその倍数になる式を使う。
二次では 22 の行を使う。二次から上げる変形のときだけ r,h を戻す。
根や特殊値での除算、基底変更、AS性と閉包の判定は本文の証明を使う。

~~~sh
python3 - <<'PY'
from sympy import Matrix, symbols, I, expand
from itertools import product
a,b,c,d,r,h,k = symbols('a b c d r h k')
abcd = [a,b,c,d]
eight = symbols('A:H')
pairs = ['00','01','10','11']
def words(l,top,mix,cubic):
    W = {}
    for key,val in zip('2222 0222 1222 0202 0212 1212 0022 0122 1022 1122 0002 0012 0021 0102 0112 0121 0211 1112'.split(),[*top,*mix,*cubic]):
        for _ in range(4):
            assert W.setdefault(key,val)==val
            val *= l
            key = key[1:]+key[0]
    return W
def eliminate(l,top,axes,rows):
    W = words(l,top,abcd,eight)
    def cut(x,y):return Matrix([[W.get(i+j,0) for j in y] for i in x])
    def back(x,y):return cut(x,axes)*cut(axes,axes).inv()*cut(axes,y)
    for y in [rows,pairs]:print((cut(rows,y)-back(rows,y)).applyfunc(expand))
    print(back(pairs,pairs))
eliminate(1,[1,0,0,1,0,0],['20','22'],['02','21','12'])
for l in [-1,1]:
    eliminate(l,[0,1,0,0,0,0],['20','22'],['02','21','12'])
    eliminate(l,[k if l==1 else 0,r,h,0,1,0],['20','21'],['22','02','12'])

def rigid(l):
    if l==-1:
        P,T,q = [1,0,0,-1],[0,1,-1,0],I
    else:
        P,T,q = [0,-1,-1,0],[1,0,0,1],1
    W=words(l,[0,0,0,0,1,0],P,[0]*8)
    L=Matrix(P)*Matrix(T).T+Matrix(T)*Matrix(P).T
    for i,j in product(range(4),repeat=2):W[pairs[i]+pairs[j]]=L[i,j]
    for ij,p,z in zip(pairs,P,[0,q,-q,0]):
        i,j=ij
        W[ij+'33']=W['33'+ij]=p
        W['3'+ij+'3']=-l*p
        W[j+'33'+i]=l*p
        W[i+'3'+j+'3']=z
        W['3'+i+'3'+j]=-l*z
    for key in map(''.join,product('0123',repeat=4)):
        assert W.get(key[1:]+key[0],0)==W.get(key,0)*(-l if key[0]=='3' else l)
    return {k:w for k,w in W.items() if w}
W,U=rigid(-1),rigid(1)
assert len(W)==len(U)==32
powers=[[2,6,0,7],[6,6,0,1],[6,2,0,7],[2,2,0,1]]
for key,val in W.items():
    dest=''.join('1023'[int(j)] if i%2==0 else j for i,j in enumerate(key))
    n=sum(powers[i][int(j)] for i,j in enumerate(key))
    assert n%2==0 and I**(n//2)*val==-U[dest]
print("32 coefficients and both cyclic identities verified")
for V,rows in [
 (W,['00 11','02 21','12 20','22 33 01 10','30 13','31 03']),
 (U,['01 10','02 20','12 21','22 33 00 11','30 03','31 13'])]:
    coeff=([[1,-1],[1,1],[1,-1],[1,1,1,-1],[1,-I],[1,-I]] if V is W else
           [[1,1],[1,-1],[1,-1],[1,1,1,1],[1,1],[1,-1]])
    B=[''.join(x) for x in product('0123',repeat=2)]
    L=Matrix([[V.get(i+j,0) for i in B] for j in B])
    N=Matrix([[dict(zip(row.split(),c)).get(i,0) for i in B] for row,c in zip(rows,coeff)])
    assert N.rank()==L.rank()==L.col_join(N).rank()==6
print("Both six-planes verified")
PY
~~~

後半は有理数体に i を加えた体で、両側の全256巡回式と、置換による非零台の全単射を確認する。
指数和は偶数なので係数の比較には八乗根自体を必要としない。
