# 二対二符号の単冪を外す式

[単冪と平方の変形](../../sections/graded_sign_unipotent.tex)の奇数切断を確認する。
行列は二つの混合位置を同じ文字順で表示している。
基礎環は有理数上の多項式環で、逆行列には特殊値で可逆な因子だけを使う。
最初に一般の二次形式で積を検査し、次に両符号について特殊点と比例行の式を確認する。
残り二行では新しい平方根 a の首一二次式による剰余を取る。
零での正則性と基底の存在、全次数AS性は本文を使う。

~~~sh
python3 - <<'PY'
from sympy import symbols, Matrix, eye, diag, expand, kronecker_product as tensor, rem
a,b,c,d,e,f,g,h,j,k,p,q,r,s,t,u,v,w = symbols('a b c d e f g h j k p q r s t u v w')
I=eye(2)
J=Matrix([[0,1],[-1,0]])
S=diag(1,s)
T=tensor(J,J)
D=diag(1,-1)
H=Matrix([[0,1],[1,0]])
K=Matrix([[a,c],[d,e]])
L=Matrix([[p,q],[r,t]])
Y=Matrix([[v,j],[j,w]])
def schur(f,K,L,Y=I):
    Q=tensor(b*S,J)+tensor(J,Y)
    R=f*(tensor(b*S,J)-tensor(J,Y))
    C=f*(tensor(S,L)-tensor(J,K))
    delta=s*b**2-Y.det()
    assert (Q*T*R*T+f*delta*eye(4)).applyfunc(expand).is_zero_matrix
    return (delta*R-f*C.T*T*R*T*C).applyfunc(expand)
for sign in [1,-1]:
    schur(sign,K,L,Y)
    W=schur(sign,K,L).subs(s,0)
    assert W[:2,2:]==K.T*K+sign*I
    assert expand(W[0,1]+b*(K.det()+sign)+a*q-c*p+d*t-e*r)==0
    assert W[2,3]==0
    W=schur(sign,K,u*K)
    assert (W[:2,2:]-(1+s*u*u)*K.T*K+sign*(s*b*b-1)*I).applyfunc(expand).is_zero_matrix
    assert expand(W[0,1]+b*((1+s*u*u)*K.det()-sign*(s*b*b-1)))==0
    assert expand(W[2,3]-s*W[0,1])==0
L=p*D+q*H
for K,L,A in [(a*I+s*b*J*L,L,(1+s*L.det())*(1-s*b*b)),
              (a*D,p*I+a*b*H,(1-s*p*p-s*b*b)/(1-s*b*b))]:
    assert K==K.T and L==L.T
    assert expand((K+L).det()-K.det()-L.det())==0
    for entry in schur(-1,K,L):
        assert rem(entry,a*a-A,a).cancel()==0
print("Schur identities verified")
PY
~~~
