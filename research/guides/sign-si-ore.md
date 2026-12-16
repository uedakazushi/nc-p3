# SI4 の Ore 因子、二次補正と共鳴表

[四位置安定群](../../sections/graded_sign_si_ore.tex)では
非対角 Lie 環の係数を、[交叉の表示](../../sections/graded_sign_binary_ore.tex)では
共鳴表の二つの比を調べる。下のシェルブロックはリポジトリの根で実行する。
前半は有理多項式、後半は b⁴+1 を法とし i=b² とした円分体である。
階数二から階数一への拡張には原稿の平坦族を使う。t の除算がある式を
t=0 へ代入しない。係数の検算は群の尽性や全次数性を判定しない。

~~~sh
python3 - <<'PY'
from itertools import product
import sympy as s
u,v,t,z,b=s.symbols('u v t z b')
W={}
for word,val in zip(('0101','0122','0133','0203','0212','0213',
                     '0221','0312','0313','0331','1213'),
                    (2,1,1,u,z,t,1,-t,z,1,v),strict=True):
    for _ in range(4):
        W[word]=val
        val*=(-1 if word[0]<'2' else 1)
        word=word[1:]+word[0]
B,C=s.symbols('B:4'),s.symbols('C:4')
def deriv(w):
    out=0
    for j,k in enumerate(w):
        for h in '0123':
            if (k<'2')==(h<'2'):continue
            coeff=(B if k<'2' else C)[2*(int(k)%2)+int(h)%2]
            out+=W.get(w[:j]+h+w[j+1:],0)*coeff*b**j
    return s.expand(out)
def rows(words):return [deriv(w) for w in words.split()]
assert rows('0002 0003 1112 1113')==[-b*u*B[1],b*u*B[0],-b*v*B[3],b*v*B[2]]
assert rows('0232 0323 1232 1323')==[b**2*z*e for e in [C[3],C[1],-C[2],-C[0]]]
for j,r in enumerate(rows('0102 0103 0121 0131')):
    assert s.expand(r.subs({u:0,v:0})-B[j]*(b**2-1 if j<2 else b**3+b)
                    -2*C[[1,3,0,2][j]]*b**(3-j//2))==0
for j,(r,q) in enumerate(zip(rows('0012 0013'),rows('0021 0031'))):
    assert s.expand((r+b*q).subs(z,0)-B[j]*(1+b*b))==0
assert s.gcd(b**4+1,b**4-1)==1
A,D,E=s.symbols('A B C')
K=s.Matrix([[A,D/2],[D/2,E]])
J=s.Matrix([[0,1],[-1,0]])
G=[{'xxxy':b**2,'xxyx':-1,'xyxx':-b**2,'yxxx':1},
   {'xyxy':b**2,'yxyx':b**2},
   {'xyyy':b**2,'yxyy':-1,'yyxy':-b**2,'yyyx':1}]
def zero(val):
    num,den=s.fraction(s.cancel(val))
    assert s.rem(den,b**4+1,b)!=0
    assert s.rem(num,b**4+1,b)==0
for w in product(range(2),repeat=4):
    i,j,k,l=w
    y=''.join('xy'[m] for m in w)
    val=J[i,j]*K[k,l]+K[i,j]*J[k,l]
    val*=b**sum(h*(2*m-1) for h,m in enumerate(w))
    zero(val-sum(c*g.get(y,0) for c,g in zip([-b**2*A,D,-E],G)))
d,e,g,h=s.symbols('d e g h')
M=s.Matrix([[d,e],[g,h]])
T=M.inv()*s.diag(1,-1)*M
t0=T[0,0]
zero(b**2*d*e*g*h/(d*h+e*g)**2-b**2*(t0**2-1)/(4*t0**2))
for p in [-1,1]:
    N=p*b**2*s.Matrix([[t,-u],[t*t/u,-t]])
    for x in N*N:zero(x)
    zero(-((b**2/(p*u))**2)/(4*(-t/u)**2*(1/b)**2)-b**2/(4*t*t))
print('SI4 Ore coefficients verified')
PY
~~~
