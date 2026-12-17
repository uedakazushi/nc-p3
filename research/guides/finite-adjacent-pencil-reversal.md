# 二印の順序と可換な側の交替

[主原稿](../../sections/finite_adjacent_pencil_reversal.tex)。[両順の判定](finite-adjacent-pencil-extension.md)で可換な側が替わる場合の検算。二つの可換対と共役類二つからなる既約な入力で有限窓が一般に存在しないことを、三段目の行列式の非消滅で示す。

リポジトリ直下で Python 3 と SymPy を使い、下記を一時ファイルに保存して `PYTHONPATH=computations python3 -P ファイル名` で実行する。各固有列の自由成分を1に取る。[三段目の組立](../../computations/verify_two_mark_one_line.py)で二段目も検査する。

```python
from sympy import *
from verify_two_mark_one_line import odd_matrix
P=diag(1,2)
Q=diag(1,3)
G=Matrix([[2,1],[1,2]])
S=(G*P*Q).inv()
A,B=Q*S,P*S
assert A*B!=B*A and B*S.inv()==P and A*S.inv()==Q
F,Y=S*(A*B).inv(),S*(B*A).inv()
E=diag(1,3)
C=Matrix([[2,1],[3,4]])
D=C+eye(2)
R=E*C*D
def solve(T):
    W=Matrix.hstack(*[(T-e*eye(2)).nullspace()[0] for e in [1,3]])
    return W.inv()
u=solve(F)
r=solve(Y.T)
v=u.inv()*(eye(2)-E)
s=r.inv()*(eye(2)-E)
g=u*A;j=v*C;m=-C.inv()*g*B;i=-A.inv()*j*D
H=B.inv()*r.T;l=(B*A).T*s*D;k=-D.inv()*r;f=-C.T*l.T*A.inv()
M=odd_matrix(A,B,C,D,R,S,g,H,i,j,k,l,f,m)
print('det',M.det(method='domain-ge'))
assert M.det(method='domain-ge')!=0
```

```text
det 25600/729
```
