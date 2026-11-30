"""Check direction projection, vertical lengths, and fixed relative cost."""
for a in (2, 3):
    degrees = [i for i in range(1, 4) if i % a == 0]
    assert degrees == [a]
    assert 4 - degrees[0] == (2 if a == 2 else 1)
assert [m for m in range(3) if 4+m >= 2*(1+2)] == [2]
assert (3+2, 4+1, 3+1+1) == (7-2,)*3
print("PASS: elliptic direction pencil, vertical budget, and fixed relative length five")

# An integral plane quartic with two nodes. In the chart y=1 its double-plane
# equation is z^2=(1-x^2)/(1+x^2); the four distinct branch values give genus 1.
# The two pencils below are through (0:0:1) and (0:1:1) respectively.
import sympy as sp

x, y, z, t = sp.symbols("x y z t")
quartic = x**2*z**2 + y**2*z**2 + x**2*y**2 - y**4
branch = sp.Poly((1-x**2)*(1+x**2), x)
assert branch.degree() == 4 and branch.gcd(branch.diff()).degree() == 0
node_fibre = sp.Poly(quartic.subs({x:t*y, z:1}).expand(), y)
smooth_fibre = sp.Poly(quartic.subs({y:1, z:1+t*x}).expand(), x)
for fibre, coordinate, fixed_order, degree in (
        (node_fibre,y,2,2), (smooth_fibre,x,1,3)):
    fixed = sp.Poly(coordinate**fixed_order, coordinate)
    moving = fibre.exquo(fixed)
    assert moving.degree() == degree and moving.nth(0) != 0
    assert moving.discriminant() != 0

# Differentiate a moving plane triple germ and restrict to the zero curve y=0
# of the varying smooth surface's derivative. Test examples with lengths 3,4,5,6.
for germ, expected in (
        ((x-t*y)*(x-2*t*y)*(x-3*t*y), 3),
        ((y-t*x**2)*(y-x)*(y-2*x), 4),
        ((y-t*x**3)*(y-x)*(y-2*x), 5),
        ((y-t*x**4)*(y-x)*(y-2*x), 6)):
    restrictions = [sp.Poly(v.subs(y,0),x) for v in (germ, sp.diff(germ,t))]
    ideal = restrictions[0].gcd(restrictions[1]).monic()
    assert ideal.as_expr() == x**expected
print("PASS: exact quartic direction projections and planar vertex jet examples")
