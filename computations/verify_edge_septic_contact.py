"""Obstruction to a moving square on the septic chart, over QQ.

Substitute a vertical radical direction and an arbitrary second vector
into all three quadrics. Check the unit ideal on a cover of the chart.
"""
from sympy import QQ, expand, groebner, symbols

r, s, x, y, f, g, d, e, p, q, t, lam = symbols('r s x y f g d e p q t lam')
v, i, j, k, l, a, b, c, inv = symbols("v i j k l a b c inv")
z, w = symbols('z w')
H = 1 + lam*r*s
equations = (x*y - d*r*r - e*s*s - t*H,
             r*(x-y) - f*s*s - p*H,
             s*(x+y) - g*r*r - q*H)


def check(subs, unit):
    # The first direction (0,0,1,v) uses both height coordinates.
    shift = {r: r+w*i, s: s+w*j, x: x+z+w*k, y: y+z*v+w*l}
    constraints = [inv*unit*v - 1]
    for eq in equations:
        jet = expand(eq.subs(shift))
        constraints.extend([eq, jet.coeff(z, 1).subs(w, 0), jet.coeff(w, 1).subs(z, 0)])
    # F has zero differential in all four ambient variables. Its restriction
    # is a nonzero square with the first direction in the radical.
    F = sum(coef*eq for coef, eq in zip((c, a, b), equations))
    constraints.extend(F.diff(var) for var in (r, s, x, y))
    jet = expand(F.subs(shift))
    constraints.extend([jet.coeff(z, 2), jet.coeff(z, 1).coeff(w, 1), jet.coeff(w, 2)-1])
    polys = [expr.subs(subs) for expr in constraints]
    variables = sorted(set().union(*(expr.free_symbols for expr in polys)), key=str)
    assert list(groebner(polys, *variables, domain=QQ, order='grevlex')) == [1]


if __name__ == '__main__':
    # At r=s=0, p=q=0 by incidence and t is a unit.
    for chart, unit in [({}, r*s), ({r: 0}, s), ({s: 0}, r), ({r: 0, s: 0}, t)]:
        check(chart, unit)
        print('PASS', chart, unit, flush=True)
