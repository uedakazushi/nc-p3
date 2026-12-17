# 整節点の旗と二角形

[証明](../../sections/nodal_digon_limits.tex)の再現。リポジトリ直下で下の Python を実行する。
[固定二節点](../../computations/verify_fixed_node_digon.py)と
[整節点](../../computations/verify_nodal_quartic_orbits.py)の生成関数から別々に四テンソルを作る。
係数は有理数上の q の Laurent 多項式と p,u の多項式であり、u は本文の r。
四切断の列と関係枠、長さ二の判別式、対称性と重み、整節点の旗に沿う最低部の
全係数を恒等式で比較する。和差基底の共通の正規化は台に影響しない。
例外因子を除く操作はなく、各因子の消滅時の議論は本文による。

```python
from pathlib import Path
src=Path('computations/verify_fixed_node_digon.py').read_text()
exec(src[:src.index('for swap in [False, True]')].replace('from quartic_plane_test import plane_check',''))
q=sy.symbols('q',nonzero=True)
p,u=sy.symbols('p u')
T={}
for w,F in final().items():
 h=sum(j*[0,-1,2,1][k] for j,k in enumerate(w))
 F=F.subs({K:1,r:-D}).subs({a:1,d:(c**2-D**3*b**2)/D,e:D**3*b**2-c**2})
 T[w]=sy.factor(F.subs({D:q**4,b:-p/q**3,c:u*q**3})*q**(h-4))
words=list(product(range(4),repeat=4))
J=[1,2,3,5,6,11]
x,y,z,w,X,v,Z,L=sy.symbols('x y z w X v Z L')
for j in range(4):
 P=sy.Matrix(16,16,[T.get(k[4-j:]+k[:4-j],0) for k in words])
 Y,B=(v,L) if j<3 else (-v,-L)
 m,n=(p,u) if j%2==0 else (u,p)
 E=sy.Matrix([x*Y-q*y*X,x*Z-q*y*Y-w*B/q-m*y*B-n*w*Y,
              x*B-w*X/q,z*X-y*Y/q-q*w*B-n*y*B-m*w*Y,
              z*Y-y*Z/q,z*B-q*w*Z])
 R=E.jacobian([x,y,z,w]).reshape(24,1).jacobian([X,v,Z,L]).reshape(6,16)
 V=R[:,J].inv()*R
 assert (P-V.T*P[J,:]).applyfunc(sy.expand).is_zero_matrix
 assert zero(P[J,J].det(method='domain-ge')+(1-p*u)**2/q**4)
 if j==0:
    M=P
    F=E.subs({x:1,X:1,v:q*y,L:w/q})
    S=F.subs(sy.solve([F[1],F[3]],z,Z))
    assert zero(S[4]-(q**4-1)*y*w*(p*q*y+w)/q**3)
    assert zero(S[5]+(q**4-1)*y*w*(q*y+u*w)/q**2)
    G=E.subs({x:0,z:0,X:0,Z:0})[[1,3],:].jacobian([v,L])
    d0,d1,d2=sy.Poly(sy.expand(G.det()),y,w).coeffs()
    assert zero(d0-d2)
print('Four frames, four determinants and point charts PASS')
H=sy.Matrix([[1,0,0,0],[0,1,0,1],[0,0,1,0],[0,1,0,-1]])
U=sy.kronecker_product(H,H)
N={k:sy.factor(f) for k,f in zip(words,(U*M*U).flat()) if sy.expand(f)}
def key(w):
 return ''.join(str(w[j::2].count(k)) for j in (0,1) for k in (1,3))
A=q*p+q*u+q**2+1
B=q*p+q*u-q**2-1
C=q*p-q*u-q**2+1
D=q*p-q*u+q**2-1
F=[1,A,B,C,D,A*C,A*D,B*D,B*C,p*q*q-u,p-q*q*u,
   p*q*q+u+2*q,p*q*q+u-2*q,p+q*q*u+2*q,p+q*q*u-2*q]
keys='0000 1010 0101 1001 0110 2011 1120 0211 1102 1100 0011 2000 0200 0020 0002'.split()
for k,f in zip(keys,F):
 assert any(sy.cancel(g/f/q**i).is_number for w,g in N.items() if key(w)==k for i in range(-3,4)),k
for k,g in N.items():
 assert k.count(0)==k.count(2) and zero(N[tuple({0:2,1:1,2:0,3:3}[i] for i in k)]*(-1)**k.count(3)+g)
 assert zero(N[k[2:]+k[:2]]**2-g**2)
assert zero(d1**2-4*d0*d2-A*B*C*D/q**4)
print('Simultaneous interchange, parity rotation, fifteen weights and discriminant PASS')
nod=Path('computations/verify_nodal_quartic_orbits.py').read_text()
exec(nod[:nod.index('def frame')])
D=q**4
b,c=-p*q**5,-u*q**3
M=cut(1,b,c,b*b/D-c*c,D)
ratios=set()
for w,g in zip(words,M.flat()):
 weight=sum([0,1,2,1][k] for k in w)
 f=cancel(g*q**(-sum(j*k for j,k in enumerate(w))))
 if weight<4:assert f==0
 if weight!=4:f=0
 if T.get(w,0):ratios.add(cancel(f/T[w]))
 else:assert f==0
assert ratios=={-1/q**4}
print("Nodal tangent limit PASS")
```

出力

```text
Four frames, four determinants and point charts PASS
Simultaneous interchange, parity rotation, fifteen weights and discriminant PASS
Nodal tangent limit PASS
```
