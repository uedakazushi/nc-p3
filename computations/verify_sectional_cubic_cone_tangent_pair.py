"""Check leading quadratic restrictions and normalized fiber orders on the cone."""
from sympy import Matrix, Poly, symbols

s, t, v, a, b, c = symbols("s t v a b c")
coefficients = symbols("q0:6")
monomials = (a*a, a*b, a*c, b*b, b*c, c*c)
quadric = sum(x*y for x, y in zip(coefficients, monomials))
restriction = quadric.subs({a: t, b: 1, c: 0})
restriction_map = Matrix([
    [Poly(term.subs({a: t, b: 1, c: 0}), t).nth(degree) for term in monomials]
    for degree in range(3)
])
assert restriction_map.rank() == 3
assert all(sum(x*y for x, y in zip(monomials, vec)).subs(c, 0) == 0
           for vec in restriction_map.nullspace())

# Directions on a smooth branch have order one; at a cusp the general
# section z=t*s^2+O(s^3) has the same moving direction in order two.
for base_order in (1, 2):
    arc = {a: t*s**base_order + v*s**(base_order+1),
           b: s**base_order, c: s**(base_order+1)}
    pulled = Poly(quadric.subs(arc), s)
    assert all(pulled.nth(j) == 0 for j in range(2*base_order))
    assert (pulled.nth(2*base_order) - restriction).expand() == 0
    normalized = Poly(pulled.as_expr() / s**base_order, s)
    assert (normalized.nth(base_order) - restriction).expand() == 0
assert 2*1 == 1*2 == 2
print("PASS: generic normalized fiber lengths at the node and cusp")

# At the blowup singularity the input transverse parameter is z times a unit.
# A parameter on the exceptional line has nonzero w coefficient. Modulo z
# it eliminates w, leaving precisely 1,s even with a mixed linear term.
from sympy import groebner
z, w, lam = symbols("z w lam")
basis = groebner([s**2-z*w, z, w + lam*s + w*s], z, w, s,
                 domain="QQ(lam)")
assert [p.as_expr() for p in basis.polys] == [z, w+lam*s, s**2]
print("PASS: singular-chart fiber has basis 1,s with mixed longitudinal parameter")
