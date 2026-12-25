"""Projection from the alternating tensor and residual intersection of (4,2), (2,4)."""
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_sextic import (
    t, r, u, v, EXAMPLE, MONOMIALS, P, incidence, conductor,
)


def secant():
    x = sp.Matrix([1, t, r, t*r])
    y = sp.Matrix([1, r, t, r*t])
    return x, (x-y).applyfunc(lambda p: sp.cancel(p/(t-r)))


def centre(s):
    # xi(u,v) = omega(s u, v)
    return s.T*sp.Matrix([[0, 1], [-1, 0]])


def residual():
    f = EXAMPLE*sp.Matrix(MONOMIALS)
    d = incidence(f)
    e = d.subs({t: r, r: t}, simultaneous=True)
    q = sp.cancel((d-e)/(t-r))
    a, b = (p.subs({u: t+r, v: t*r}).expand() for p in conductor(f))
    assert (q-b).expand() == (d-a-t*b).expand() == 0
    gb = sp.groebner([d, q], t, r, modulus=P)
    cut = sp.groebner([d, q, t-r], t, r, modulus=P)
    return dimension(gb), dimension(cut)


def dimension(gb):
    exps = [f.LM(order=gb.order).exponents for f in gb.polys]
    m = min(i for i, j in exps if j == 0)
    n = min(j for i, j in exps if i == 0)
    return sum(all(a < i or b < j for i, j in exps) for a in range(m) for b in range(n))


if __name__ == '__main__':
    print('secant centre:', list(secant()[1]))
    print('residual, diagonal:', residual())
