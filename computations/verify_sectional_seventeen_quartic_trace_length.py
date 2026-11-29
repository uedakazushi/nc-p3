"""Exact sectional lengths and exceptional-line intersections."""
from sympy import Matrix, expand, groebner, symbols

x,y,s,t,c,m = symbols('x y s t c m')
for forms, basis in [([x*x,y*y],[1,x,y,x*y]),([x*x,x*y,y*y],[1,x,y])]:
    gb = groebner(forms,x,y)
    leading = [p.LM(order=gb.order).exponents for p in gb.polys]
    standard = [x**i*y**j for i in range(4) for j in range(4)
                if not any(i >= a and j >= b for a,b in leading)]
    assert set(standard) == set(basis)
assert expand(Matrix([[c*s,m*s],[m*s,t]]).det()-s*(c*t-m*m*s)) == 0
assert Matrix([[0,s],[s,t]]).det() == -s*s
print("PASS: flat slice lengths and secant/tangent exceptional fibers")
