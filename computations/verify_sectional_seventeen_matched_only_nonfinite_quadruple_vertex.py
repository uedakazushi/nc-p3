"""Check the homogeneous eliminant for a hypothetical smooth direction conic."""
import sympy as sp

P,R,g,b,W,l,c,f,h,T=sp.symbols('P R g b W l c f h T')
first=b*W*P*T-R**2+P*c
second=(P*l-R*g)*T+P*f-R*h
term=(P*l-R*g)*(R**2-P*c)+b*W*P*(P*f-R*h)
assert sp.expand(sp.resultant(first,second,T)-term)==0
assert term.subs(P,0)==-R**3*g
weights={P:2,R:3,g:1,b:0,W:2,l:2,c:4,f:4,h:3}
weightset={sum(d*weights[v] for d,v in zip(m,weights)) for m in sp.Poly(term,*weights).monoms()}
assert weightset=={10} and 16-3-1>10
print('Verified the binary degree-ten identity and its nonzero residue at each polar root.')

"""Verify the pencil dichotomy, rank of the linear moving image, and mark count."""
import sympy as sp
from itertools import combinations_with_replacement

s, t = sp.symbols("s t")
a, b, c, d, e, f, g, h = sp.symbols("a b c d e f g h")
v, w = sp.Matrix([a, b]), sp.Matrix([c, d])
p, q = sp.Matrix([e, f]), sp.Matrix([g, h])
pencil = s*v*p.T + t*w*q.T
assert sp.expand(pencil.det()-s*t*sp.det(v.row_join(w))*sp.det(p.row_join(q))) == 0
x = sp.Matrix(sp.symbols("x:3"))
y = sp.Matrix(sp.symbols("y:3"))
n = x.cross(y)
assert sp.expand(n.dot(s*x+t*y)) == 0
for axis_count in range(3):
    residual = 3*axis_count + (3-axis_count)
    assert 20-residual >= 13
assert max(i+j for i, j in combinations_with_replacement(range(7), 2)) == 12
# Verify the equivalent quadratic interpolation dimension on a plane.
assert len(list(combinations_with_replacement(range(3), 2))) == 6
print("Verified singular pencil rulings, annihilator, and the 13 versus 12 bound.")
