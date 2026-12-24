"""Two polarizations on the six-line curve of the mixed Bell component.

The first embedding is normalized as in lem:mixed-reduced-graph.
Input for the quotient bundle, in chosen frames, consists of the transport
from a to b and those to B at 1, -1, i and -i, in this order. All input
scalars are exact Gaussian rationals. Isomorphism is considered over C.
"""
import sympy as sp


def _frames(data):
    t = tuple(sp.expand_complex(sp.sympify(x)) for x in data)
    if len(t) != 5 or any(z.is_zero is not False or not all(
            a.is_Rational is True for a in z.as_real_imag()) for z in t):
        raise ValueError('Expected five nonzero Gaussian rationals')
    d, c, cp, e, ep = t
    if c+cp != 0 or e+ep != 0:
        raise ValueError('The transports in each pair must be opposite')
    return t


def category(data):
    """Return the complete geometric invariant and the two jump tests."""
    d, c, _, e, _ = _frames(data)
    s = sp.cancel(c/(d*e))
    m = sp.expand_complex(sp.cancel(s**2+s**-2))
    return m, {sp.Integer(-2): 'C4', sp.Integer(2): 'V4'}.get(m, 'C2'), m == -2


def _restrictions(d, c, cp, e, ep):
    """Restrict a bilinear form to each component in three coefficients."""
    a, u, w, b = sp.eye(4).columnspace()
    lines = [(u, w, 1), (a, b, 1/d)]
    lines.extend((a, u+t*w, 1/k) for t, k in [(1, c), (-1, cp)])
    lines.extend((b, u+t*w, 1/k) for t, k in [(sp.I, e), (-sp.I, ep)])
    rows = []
    for p, q, f in lines:
        for z in (p*p.T, f*p*q.T+q*p.T, f*q*q.T):
            rows.append(z.reshape(1, 16))
    return sp.Matrix.vstack(*rows)


def kernel(data):
    """The six relations in independent frames on the two positions."""
    rows = _restrictions(*_frames(data))
    relations = sp.Matrix.hstack(*rows.nullspace())
    if relations.shape != (16, 6):
        raise ArithmeticError('Product of sections did not have rank ten')
    return relations
