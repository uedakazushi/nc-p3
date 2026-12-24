"""Two ordinary forms over a field where a^2+b^2=-1, without adjoining i."""
from __future__ import annotations

from sympy import Float, Matrix, S, cancel, eye, kronecker_product


def polygon_forms(r, a, b):
    """Return both relation spaces above C for d=r^2, n=r^3, in row-major order."""
    r, a, b = map(S, (r, a, b))
    if any(x.has(Float) for x in (r, a, b)):
        raise ValueError('Expected exact parameters')
    if not cancel(r*(r**4-1)):
        raise ValueError('Expected a nonzero r with r^4 != 1')
    if cancel(a**2+b**2+1):
        raise ValueError('Expected a^2+b^2=-1')
    return _forms(r, a, b)


def _forms(r, a, b):
    l = (r+1)/(r-1)
    p, q = (r*r-1)/(r*r+1), 2*r/(r*r+1)
    e = eye(16)

    def row(line, columns, values, den=S.One):
        x = e[line, :] if isinstance(line, int) else line
        for j, v in zip(columns, values, strict=True):
            x[j] = v/den
        return x

    even, odd = [10, 11, 14, 15], [8, 9, 12, 13]
    z = Matrix.vstack(
        row(e[0, :]-e[5, :], even, [b, -a, -a, -b], r),
        row(e[1, :]+e[5, :], even, [a-b-l, a+b+l, a+b-l, -a+b-l], 2*r),
        row(e[2, :]+e[7, :], odd, [a*p, -b*p+q, b*p-q, a*p]),
        row(3, odd, [b*p+q, a*p+1, -a*p+1, b*p+q], 2),
        row(e[4, :]-e[5, :], even, [a+b+l, -a+b-l, -a+b+l, -a-b+l], 2*r),
        row(6, odd, [-b*p-q, -a*p+1, a*p+1, -b*p-q], 2))
    # In the descended basis the half-turn on the second factor is projectively J.
    j = Matrix([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    return z, z*kronecker_product(eye(4), j).T
