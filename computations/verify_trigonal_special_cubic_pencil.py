"""Check the special-fibre minors, the cubic identity and line-factor boundary cases."""
from sympy import Matrix, Poly, expand, gcd, symbols

u, v, a, b, z, k, s, h = symbols("u v a b z k s h")
l_a, l_b, l_z, m_a, m_b, m_z = symbols("l_a l_b l_z m_a m_b m_z")
first = l_a*a + l_b*b + l_z*z
second = m_a*a + m_b*b + m_z*z
rows = Matrix([u*k+s*first, v*k+s*second, -u*a-v*b]).jacobian([a,b,z,k])
special = Matrix([(-1)**j * rows[:, [i for i in range(4) if i != j]].det().expand().coeff(s,1)
                  for j in range(4)])
residual = ((v*first-u*second).subs({a:v*h, b:-u*h})).expand()
expected = Matrix([v*residual.coeff(z), -u*residual.coeff(z), -residual.coeff(h), 0])
assert (special-expected).applyfunc(expand) == Matrix.zeros(4,1) or (
    special+expected).applyfunc(expand) == Matrix.zeros(4,1)
# Test the generic binary forms, including the residual cubic identity on a full line.
c0, c1, c2, d0, d1, d2, d3 = symbols("c0:3 d0:4")
tangent = c0*a**2+c1*a*b+c2*b**2
binary = d0*a**3+d1*a**2*b+d2*a*b**2+d3*b**3
for quad, cub, length in [(tangent,binary,0), (a*b,a*(a+b)**2,1),
                           (a*a,a*a*(a+b),2), (0*a,a*a*b,3), (a*b,0*a,2)]:
    direction = {a:v,b:-u}
    quad_dir, cub_dir = quad.subs(direction), cub.subs(direction)
    coords = [v*quad_dir,-u*quad_dir,-cub_dir]
    factor = gcd(gcd(*coords[:2]), coords[2])
    assert Poly(factor,u,v).total_degree() == length
    equation = z*quad+cub
    assert expand(equation.subs({a:v*h,b:-u*h})-h*h*(z*quad_dir+h*cub_dir)) == 0
    assert expand(equation.subs(dict(zip((a,b,z),coords)),simultaneous=True)) == 0
print("PASS four first-order minors, primitive residual pencil and line factors of lengths 0 to 3")
# The homogeneous coefficients after removing the special ruling have degrees 0 and 1.
t, r = symbols("t r")
column1 = Matrix([k,0,-a])*r + t*Matrix([a+z,b,k])
column2 = Matrix([0,k,-b])*r**2 + t*r*Matrix([a,k,z])+t**2*Matrix([b,a,z])
direction = Matrix([a,b,k])
fixed = [expand(column1.dot(direction)).coeff(t,1),
         expand(column2.dot(direction)).coeff(t,1).coeff(r,1),
         expand(column2.dot(direction)).coeff(t,2)]
assert expand(column1.dot(direction)-t*fixed[0]) == 0
assert expand(column2.dot(direction)-t*(r*fixed[1]+t*fixed[2])) == 0
assert all(Poly(f,a,b,z,k).total_degree()==2 and f.subs({a:0,b:0,k:0})==0 for f in fixed)
print("PASS three quadratic coefficients and the distinguished base point")
