# 四移動の接写像を残す三次初期式

[局所二分法](../../sections/fixed_tangent_monodromy.tex)では、位置 i の接座標を i+4 で読む時だけ変換を入れる。重み二の関係行列は合同変換され、最後へ回す一つの入力は逆行列で読む。以下はその二切断の等式以後の係数を有理関数体で検算する。等式は全て Laurent 多項式で、変数のうち l,m,r,s,t,u,K は可逆とする。n は任意、a,b,c,d も任意である。射影方向の選択と共通方向への帰着、行列が可逆になる理由は本文を参照。

[純四次の被覆](../../sections/seventeen_global_cover.tex)で、特異固定点は局所長一に限られる。固定長三の最後の候補では s と e の一致を使わず、純曲線の四辺を用いる。下の最後の検証器は D=0 での保存型に対する十三次小行列式と三次元核の全母数検査を含む。特殊値 r=1,-1 は接点の固有値一によって先に除く。

~~~sh
set -e
python3 - <<'PY'
from sympy import Matrix, symbols, cancel, expand
a,b,c,d,r,s,t,u,l,m,n,K,x,y=symbols('a b c d r s t u l m n K x y')
A,B,C,D=[Matrix([[h,1],[j,0]]) for h,j in zip([a,b,c,d],[r,s,t,u])]
v=Matrix([x,y])
def system(G):
    def eq(word):
        i,j,p,q=[int(z)-1 for z in word]
        return (A[i,j]*C[p,q]+K*B[i,j]*D[p,q]
                -K*B[j,p]*(D*G.inv())[q,i]-C[j,p]*(G.T*A)[q,i])
    F=(v.T*A*v)[0]*C.T*v-K*(v.T*B*v)[0]*D*G.inv()*v
    return eq,F
def check(values, expected):
    assert len(values)==len(expected)
    assert all(cancel(z-w)==0 for z,w in zip(values,expected)),(values,expected)
eq,F=system(Matrix([[0,l],[m,0]]))
check([eq(z).subs({a:0,b:0,c:0,d:0}) for z in ('1212','2112')],[K+1,K*s+r])
eq,F=system(Matrix([[l,0],[n,m]]))
check([eq(z) for z in ('2112','1221','1122','2211')],
      [K*s+r,K*u+t,-(K*u+l*m*r)/l,-(K*s+l*m*t)/m])
def sub(z,S):
    return z.subs(S,simultaneous=True)
def reduced(sign):
    return {K:-r/s,t:sign*r,u:sign*s,m:sign/l}
def alternating(S):
    return [sub(eq(z),S) for z in ('1212','2121')]
check(alternating(reduced(-1)),[-(r*(l+r*s)+s*(-l+r*s))/(l*s),
                                 -(r*(l+r*s)-s*(-l+r*s))/s])
check(alternating(reduced(1)),[-(l+r*s)*(r-s)/(l*s),(l+r*s)*(r-s)/s])
f,g=[expand(sub(z,reduced(1))) for z in F]
check([f.coeff(y,2),g.coeff(y,1),g.coeff(y,2),g.coeff(y,3)],
      [x*r*(l*s+l+r*s+s)/s,x**2*(l*r+l+r*s+r)/l,0,0])
def rest(R,S,L,M,N):
    data={r:R,s:S,t:R,u:S,K:-1 if R==S else -R/S,l:L,m:M,n:N}
    return ([sub(eq(z),data) for z in ('1112','1121','1211','2111','1111')],
            [sub(z,data) for z in F])
def eliminate(E,C,D):
    det=cancel(Matrix([[z.diff(h) for h in (c,d)] for z in E[:2]]).det())
    assert det!=0 and all(w.is_number or w in (r,l) for w in det.as_powers_dict())
    return [sub(z,{c:C,d:D}) for z in E]
E,_=rest(-1,-1,l,1/l,0)
check(eliminate(E,b*l+b-a*l,a*l*l+a*l-b*l)[:4],
      [0,0,-(l+1)*((l+1)*a-2*b),(l+1)*(2*l*a-(l+1)*b)])
E,_=rest(-l,-l,l,1/l,0)
check(eliminate(E,2*b-a,(2*a-b)*l**2)[:4],
      [0,0,-(3*l*l+1)*a+2*(l*l+1)*b,l*(2*(l*l+1)*a-(l*l+3)*b)])
E,_=rest(-1,-1,1,1,n)
check(E[:4],[a-2*b+c,-2*a+b+d,a+c-2*d,b-2*c+d])
E,F=rest(r,1/r,-1,-1,n)
C0=(-a+b*r*r+b*r)/r
D0=(a*r+a-b*r-n*r*r-n*r)/r**2
q=(-2*a+2*b*r+n*r)/r
check(eliminate(E,C0,D0),[0,0,(r+1)*q,(r+1)*q,(a+b*r)*q])
f,g=[expand(sub(z,{c:C0,d:D0}).subs(a,b*r+n*r/2)) for z in F]
check([g,f.coeff(y,1),f.subs(n,0)],[n*r*x**3/2,-n*r*x*x/2,0])
print('Tangent monodromy coefficients verified')
PY
python3 computations/verify_tacnode_length_two.py
~~~
