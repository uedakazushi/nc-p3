"""Corner orders, the two scroll degrees, and the low-degree mark bounds."""
from sympy import Matrix, expand, symbols
G,e1,e2,e3,es=(Matrix.eye(5).col(i) for i in range(5))
M,T=G-e1-e2,e2
H=3*G-2*e1-2*e2-e3-es
assert H-(e1-e3-es)==3*M+T
t,w=symbols("t w")
for d in (2,3,4):
    h=sum((j+1)*t**(d-j)*(t*w)**j for j in range(d+1))
    derivative=expand(h/t).diff(t).subs(t,0)
    assert (derivative==0)==(d>=3)
A=Matrix([1,t*t,0])
B=Matrix([1+t,t*t,t**3])
assert B.cross(B.diff(t)).subs(t,0)==Matrix.zeros(3,1)
assert max(p.as_poly(t).degree() for p in A.cross(B))==5
assert 6+9+3<20 and 6+12<20 and 4*3+8==20 and 3*3>7
print("Corner-jet criterion, rational scroll projection, binary plane degree and mark deficits verified.")
from sympy import Poly, gcd
assert 12-2 < 11 and max(8+k for k in range(3)) < 11
assert all(h+2*k < 11 for h in range(7) for k in range(min(h,2)+1))
# A stationary cubic with a primitive quintic cross product, including infinity.
A=Matrix([t*t+2,t+3,2])
B=Matrix([1+t,t*t,t**3])
P=A.cross(B)
assert gcd(gcd(Poly(P[0],t),Poly(P[1],t)),Poly(P[2],t)).degree()==0
assert max(Poly(p,t).degree() for p in P)==5
assert expand(P[0]).coeff(t,0)==expand(P[0]).coeff(t,1)==0
assert Matrix([[expand(p).coeff(t,i) for i in range(6)] for p in P]).rank()==3
print("Trace bounds for both vertices, primitive degree-five projection and double cusp direction verified.")
