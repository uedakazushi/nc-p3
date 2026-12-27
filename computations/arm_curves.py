"""Exact cross-ratios and reconstruction for the four arms on the cross-ratio six-line component X_6.

Use rational homogeneous pairs for the endpoints. Arm numbers run from 0 to 3.
A row in the output matrix evaluates a relation in the order (p0,p1,q0,q1)
in both positions. Pairing the two main components uses these frames.
"""
from itertools import permutations, product
import sympy as sp


def _point(coords):
    p = tuple(map(sp.sympify, coords))
    if len(p) != 2 or any(not a.is_Rational for a in p) or not any(p):
        raise ValueError('Use a nonzero pair of rational coordinates')
    return tuple(a/next(v for v in p if v) for a in p)


def _curves(p, q):
    p, q = [tuple(map(_point, points)) for points in (p, q)]
    if len(p) != 4 or len(q) != 4:
        raise ValueError('Use four pairs of endpoints')
    if len(set(p)) < 4:
        p, q = q, p
    if len(set(p)) != 4 or max(map(q.count, q)) > 2:
        raise ValueError('One line must have four endpoints and no endpoint may occur three times')
    return p, q


def _cross(pts, indices):
    def bracket(i, j):
        a, b = pts[indices[i]]
        c, d = pts[indices[j]]
        return a*d-c*b
    denom = bracket(0, 3)*bracket(1, 2)
    if not denom:
        return None
    return bracket(0, 2)*bracket(1, 3)/denom


def partitions(p, q):
    """Return each admissible bipartition as the pair containing arm 0, with b."""
    p, q = _curves(p, q)
    found = {}
    for perm in permutations(range(4)):
        u, v = _cross(p, perm), _cross(q, perm)
        if u is None or v is None or u+v != 2 or u == v:
            continue
        part = tuple(sorted(perm[:2] if 0 in perm[:2] else perm[2:]))
        value = -(u-1)**2
        if found.setdefault(part, value) != value:
            raise ArithmeticError('The partition did not determine b')
    if not found:
        raise ValueError('No admissible labelling')
    if len(found) != 2 or sp.prod(found.values()) != 1:
        raise ArithmeticError('The two choices of origin must exchange b with its reciprocal')
    return dict(sorted(found.items()))


def invariant(p, q):
    """The class after forgetting the origin: b+1/b and the number of triple points."""
    p, q = _curves(p, q)
    return sum(partitions(p, q).values()), 4-len(set(q))


def _pure():
    rows = sp.zeros(6, 16)
    for i, j in product(range(2), repeat=2):
        rows[i+j, 4*i+j] = rows[3+i+j, 4*(i+2)+j+2] = 1
    return rows


def _mixed(p, q, r, s):
    # The two coefficients of a relation are evaluated on p*s and q*r.
    row = sp.zeros(1, 16)
    for i, j in product(range(2), repeat=2):
        row[4*i+j+2] = p[i]*s[j]
        row[4*(2+i)+j] = q[i]*r[j]
    return row


def kernel(p, q, part=None):
    """Reconstruct a first edge, with a default choice of origin if omitted."""
    p, q = _curves(p, q)
    choices = partitions(p, q)
    part = next(iter(choices)) if part is None else tuple(sorted(part))
    if part not in choices:
        raise ValueError('Choose one admissible pair containing arm 0')
    rows = _pure()
    for i, (a, b) in enumerate(zip(p, q)):
        sign = 1 if i in part else -1
        rows = rows.col_join(_mixed(a, b, a, [sign*v for v in b]))
    relations = rows.nullspace()
    if len(relations) != 6:
        raise ArithmeticError('Unexpected restriction rank')
    return sp.Matrix.hstack(*relations)


def isolated_rows(omega):
    """For the five-line curve, return the reduced restrictions and two transverse jets."""
    w = sp.sympify(omega)
    if sp.expand(w*w+w+1) != 0:
        raise ValueError('Use an exact primitive cube root')
    zero, infinity, one = (1, 0), (0, 1), (1, 1)
    rows = _pure()
    for v, lam in [(zero, 1), (infinity, 1), (one, w)]:
        rows = rows.col_join(_mixed(v, v, v, [lam*a for a in v]))
    p, q = (1, -w), (1, -w*w)
    return rows, _mixed(p, infinity, p, (w, 0)), _mixed((0, w), q, zero, q)
