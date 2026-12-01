"""Check the quintic system, the flag normal form and the irreducible tangency condition."""
from itertools import combinations
import sympy as sp

x, y, z, k, b = sp.symbols("x y z k b")
coordinates = (x, y, z)
conics = (k*x*y-k*y*z+x*z, k*y*z+x*y-x*z, x*y-x*z-y*z)
psi = sp.Matrix((x*conics[1]*conics[2], y*conics[0]*conics[2], z*conics[0]*conics[1]))
vertices = [(1,0,0),(0,1,0),(0,0,1)]
directions = [(0,1,1),(1,0,1),(k,1,0)]
u, v = sp.symbols("u v")
for i, (point, tangent) in enumerate(zip(vertices, directions)):
    transverse = next(j for j in range(3) if j!=i and tangent[j] != 0)
    # After the first blowup, u is exceptional and the successor is u=v=0.
    curve = [point[j]+u*(tangent[j]+int(j==transverse)*v) for j in range(3)]
    sub = dict(zip(coordinates, curve))
    for term in psi:
        transformed = sp.Poly(term.subs(sub),u,v)
        assert all(a >= 2 and a-2+c >= 2 for (a,c),_ in transformed.terms())
    for j, conic in enumerate(conics):
        linear = sp.expand(conic.subs(sub).subs(v,0)).coeff(u,1)
        assert (linear == 0) == (i!=j)
    special = sp.expand((x*y-y*z-z*x).subs(sub).subs({v:0,k:-1}))
    assert special.coeff(u,1)==0

# Coplanarity of Psi(A), its derivative along AB, and Psi(B).
chart = {z:1}
at_a = psi.subs(chart)
directional = (b*psi.diff(x)+psi.diff(y)+psi.diff(z)).subs(chart)
at_b = psi.subs({x:b, y:1, z:1})
tangent_test = sp.det(sp.Matrix.hstack(at_a, directional, at_b))
excluded_factors = (y-1)*(k+1)*conics[0].subs(chart)
incidence = sp.Poly(sp.cancel(tangent_test/excluded_factors), b)
assert incidence.degree() == 2
assert sp.gcd_list(incidence.all_coeffs()) == 1
delta = sp.discriminant(incidence.as_expr(), b)
at_branch = {x:2, y:3, k:2}
assert delta.subs(at_branch) == 0
assert delta.diff(k).subs(at_branch) == 30720
print("Verified the quintic flag conditions and the primitive, geometrically irreducible tangency equation.")
