"""Loss of six stationary points in a cubic pencil, and separation at infinity."""
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_critical import X, gradient
from reflection_square_roots import ALL, ETA, ZERO, restriction

x, y, z = X
t = sp.Symbol("t")


def example():
    f = x*y + x*x*y + y**3 + x*z*z
    gb = sp.groebner(list(gradient(f)), *X, order='grevlex', domain=sp.QQ)
    lm = [g.LM(order=gb.order).exponents for g in gb.polys]
    basis = [m for degree in range(4) for m in sp.itermonomials(X, degree, degree)
             if not any(all(a >= b for a, b in zip(sp.Poly(m, *X).monoms()[0], l))
                        for l in lm)]
    basis.sort(key=sp.default_sort_key)
    columns = [sp.Poly(gb.reduce(f*m)[1], *X) for m in basis]
    mult = sp.Matrix([[p.coeff_monomial(b) for p in columns] for b in basis])
    return lm, sp.factor(mult.charpoly(t).as_expr()), mult.rank()


def roots():
    p = [ETA]*6
    zero = [r for r in ALL if restriction(p, r) == ZERO]
    other = [r for r in ALL if restriction(p, r) == ETA]
    return len(zero), sp.Matrix(zero).rank(), len(other)


def fermat():
    u, v = sp.symbols('u v')
    velocities = [i*u+j*v for i in (1, -1) for j in (1, -1)]
    return sp.factor(sp.discriminant(sp.prod(t-b for b in velocities), t))


if __name__ == '__main__':
    print('leading monomials, critical values, rank:', example())
    print('zero periods, rank, periods eta:', roots())
    print('Fermat velocity discriminant:', fermat())
