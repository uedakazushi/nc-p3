"""A nodal septic specializing to a genus-three double cover."""
from itertools import product

import sympy as sp


def section(x, y):
    return y*(x**2-1)+(11*x**2-29*y**2)/12


def example():
    # E: y^2=x^3-3*x^2/2+x, O and (0,0) marked.
    x, y, v, m = sp.symbols("x y v m")
    assert sp.cancel(x**4*section(1/x, -y/x**2)-section(x, y)) == 0
    # v=y/x and m=x-1/x; the translation takes (v,m) to (-v,-m).
    f = m*m-((v*v+sp.Rational(3, 2))**2-4)
    eq = v*m+(11-29*v*v)/12
    residual = sp.Poly(-sp.resultant(f, eq, m), v)
    assert residual.gcd(sp.Poly(f.subs(m, 0), v)).degree() == 0
    assert residual.eval(0) != 0
    nodes = ((2, 2), (sp.Rational(1, 2), -sp.Rational(1, 2)))
    for a, b in nodes:
        assert section(a, b) == 0
        assert 2*b*b == 2*a**3-3*a*a+2*a
    return sp.factor(residual.as_expr()), nodes


def pencil_indices():
    # 2 = chi(M), and h^0=2. If a fixed divisor D occurs, H=2F.
    return [(d, p) for d, p in product(range(0, 6, 2), range(1, 5))
            if d+4*p == 4]


def dual_kernel():
    rank = 4
    form = sp.diag(1, 2, 1, 2)
    dual = 2*form.inv()
    points = list(product((0, 1), repeat=rank))

    def kernel(matrix):
        return {p for p in points if all(c % 2 == 0 for c in matrix*sp.Matrix(p))}

    return kernel(dual), {tuple(c % 2 for c in form*sp.Matrix(p)) for p in points}


if __name__ == "__main__":
    print(example(), pencil_indices())
    print(sorted(dual_kernel()[0]))
