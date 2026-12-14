"""Exact checks for the fixed hyperplane in the two-centre septic chart."""
from sympy import Matrix, Poly, QQ, eye, expand, groebner, symbols

r, s, h, u, v, f, g, p, q, d, e, t, L = symbols('r s h u v f g p q d e t L')
F, G = f*s**2+p*L*r*s, g*r**2+q*L*r*s
poly = Poly(r**2*G**2-s**2*F**2-4*r**2*s**2*(d*r**2+e*s**2+t*L*r*s), r, s)
assert [expand(x-y) for x, y in zip(
        [poly.nth(i, 6-i) for i in range(6, -1, -1)],
        [g**2, 2*g*q*L, q**2*L**2-4*d, -4*t*L, -p**2*L**2-4*e, -2*f*p*L, -f**2])] == [0]*7

# Columns in basis 1,a,b,ab. The equations a^2=d+bg, b^2=-e+af are monic
# with relatively prime leading terms in a graded order.
A = Matrix([[0,d,0,-e*g],[1,0,0,f*g],[0,g,0,d],[0,0,1,0]])
B = Matrix([[0,0,-e,d*f],[0,0,f,-e],[1,0,0,f*g],[0,1,0,0]])
I = eye(4)
assert A*B == B*A and A*A == d*I+g*B and B*B == -e*I+f*A
M = t*I-p*A+q*B
special = {f:0, g:0, d:q**2*L**2/4, e:-p**2*L**2/4}
a, b = q*L/2, p*L/2
ev = Matrix([[1,a,b,a*b]])
assert (ev*M.subs(special).subs(t,0)).applyfunc(expand) == Matrix.zeros(1,4)
assert M.subs(special).subs(L,0).det().expand() == t**4

for x, y, z, c, k, sign in [(r,u,v,p,q,1), (s,v,u,q,p,-1)]:
    fixed = groebner([x*y,z,z*z-y*y], x,y,z, domain=QQ)
    assert set(fixed) == {x*y, z, y**2}
    eqs = Matrix([x*y-c*h**2, k**2*h**4-y**2-sign*4*t*h**2])
    jac = eqs.jacobian([x,y,h])
    assert jac[0,0] == y and jac[0,1] == x
    # Linear coefficient in h a unit for EVERY t != 0, even with c=k=0.
    assert jac[1,2].diff(h).subs(h,0) == -sign*8*t
print('PASS: torus coefficients, forbidden character, determinant and both endpoints')
