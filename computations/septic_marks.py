"""Marks on smooth genus-five covers of elliptic quartics.

In the four-square chart, rows of L give the four binary linear forms
and Q gives the quadratic branch section. The input section must have
simple zeros. The examples verify this condition over the rationals.
"""

from dataclasses import dataclass
from itertools import combinations, permutations

import sympy as sp

from septic_elliptic import EllipticData


def partitions(four):
    i, *others = four
    for j in others:
        yield (i, j), tuple(k for k in others if k != j)


@dataclass(frozen=True)
class Mark:
    split: tuple
    # None encodes the four pairs of the invariant case.
    point: tuple | None

    @property
    def count(self):
        return 4 if self.point is None else 1


def _validate(L, Q):
    if L.shape != (4, 2) or Q.shape != (4, 4) or Q != Q.T:
        raise ValueError("Expected four linear forms and a symmetric matrix")
    if any(x.is_Rational is not True for m in (L, Q) for x in m):
        raise ValueError("Expected rational coefficients")
    if any(not L.extract(pair, (0, 1)).det() for pair in combinations(range(4), 2)):
        raise ValueError("The elliptic base must be smooth")


def marks(L, Q):
    """All admissible pairs for one elliptic quotient of a smooth curve."""
    _validate(L, Q)
    result = []
    for left, right in partitions(range(4)):
        M = Q.extract(left, right)
        if M.det():
            continue
        if M.is_zero_matrix:
            result.append(Mark((left, right), None))
            continue
        a, b = M.T.nullspace()[0], M.nullspace()[0]

        def parameter(pair, vector):
            return L.extract(pair, (0, 1)).inv()*vector.applyfunc(lambda t: t*t)

        s, t = parameter(left, a), parameter(right, b)
        if s.row_join(t).det():
            continue
        scale = next(u/v for u, v in zip(s, t, strict=True) if v)
        if (a.T*Q.extract(left, left)*a+scale*b.T*Q.extract(right, right)*b)[0]:
            continue
        # The other point of the pair has the opposite sign on the right.
        point = [None]*4
        for j, value in zip(left+right, list(a)+list(sp.sqrt(scale)*b), strict=True):
            point[j] = value
        result.append(Mark((left, right), tuple(point)))
    return result


def bielliptic_count(Q):
    return 1+sum(all(i == j or Q[i, j] == 0 for j in range(4)) for i in range(4))


def equations(L):
    return [sp.diag(*v) for v in L.T.nullspace()]


def rational_lift(L, Q, mark):
    """Use the earlier category reconstruction if one marked point is rational."""
    _validate(L, Q)
    if mark.point is None or mark not in marks(L, Q):
        raise ValueError("Expected a specific pair produced by marks")
    order = sum(mark.split, ())
    a, b, c = (m.extract(order, order) for m in equations(L)+[Q])
    data = EllipticData(a, b, sp.Matrix([mark.point[i] for i in order]), c)
    data.profile()
    return data


def smooth_branch(L, Q):
    """Check reducedness on the elliptic curve, in four projective charts."""
    _validate(L, Q)
    X = sp.Matrix(sp.symbols("x0:4"))
    eq = sp.Matrix([(X.T*m*X)[0].expand() for m in equations(L)+[Q]])
    jac = eq.jacobian(X)
    minors = [jac[:, j].det() for j in combinations(range(4), 3)]
    for i in range(4):
        chart = {X[i]: 1, **dict.fromkeys(X[:i], 0)}
        polys = [f.subs(chart) for f in list(eq)+minors]
        if i == 3:
            return any(polys)
        if list(sp.groebner(polys, *X[i+1:], order="grevlex", domain=sp.QQ)) != [1]:
            return False
    return True


def _det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def _ratio(a, b, c, d):
    return _det(a, c)*_det(b, d), _det(a, d)*_det(b, c)


def projectivities(points, paired=False):
    """Permutations preserving cross ratios, and matching consecutive pairs if requested."""
    if any(not _det(a, b) for a, b in combinations(points, 2)):
        raise ValueError("Points must be distinct")
    target = [_ratio(*points[:3], w) for w in points[3:]]
    for perm in permutations(range(len(points))):
        if paired and any(perm[i]//2 != perm[i+1]//2 for i in (0, 2, 4)):
            continue
        image = [points[i] for i in perm]
        if all(not _det(pair, _ratio(*image[:3], w))
               for pair, w in zip(target, image[3:], strict=True)):
            yield perm


def orbit_sizes(points):
    """Stabilizer order and orbit sizes. For six points the pairs are consecutive."""
    n = len(points)
    if n not in (5, 6):
        raise ValueError("Expected five points or six paired points")
    if n == 6:
        def quad(a, b):
            return a[1]*b[1], -a[0]*b[1]-a[1]*b[0], a[0]*b[0]

        p, q, r = (quad(points[i], points[i+1]) for i in (0, 2, 4))
        if not sum((-1)**i*p[i]*_det(q[:i]+q[i+1:], r[:i]+r[i+1:]) for i in range(3)):
            raise ValueError("Dependent binary quadrics, use the five-point model")
        choices = set(range(n))

        def action(g, choice):
            return g[choice]
    else:
        def pairing(split):
            return frozenset(map(frozenset, split))

        choices = {(i, pairing(split)) for i in range(5)
                   for split in partitions([j for j in range(5) if i != j])}

        def action(g, choice):
            i, split = choice
            return g[i], pairing([[g[j] for j in pair] for pair in split])

    group = list(projectivities(points, paired=n == 6))
    sizes = []
    while choices:
        x = next(iter(choices))
        orbit = {action(g, x) for g in group}
        assert orbit <= choices
        choices -= orbit
        sizes.append(len(orbit))
    return len(group), sorted(sizes)


def examples():
    # Rational matrices in the chart X_i^2 = l_i(t).
    ones = sp.ones(4)
    x, y, z, w = sp.eye(4).columnspace()
    L = sp.Matrix([[1, 0], [1, 1], [1, 3], [1, 7]])
    h = y*y.T-x*x.T
    u, v = x-y, z-w
    yield "one pair", L, (u*v.T+v*u.T+2*(x*y.T+y*x.T)+3*(z*w.T+w*z.T)
                          -10*(x*x.T)+4*h)
    yield "triangle", L, ones+3*h
    L0 = sp.Matrix([[0, 1], [1, 0], [1, 3], [1, 7]])
    yield "triangle at a coordinate zero", L0, (x*ones[:1, :]+ones[:, :1]*x.T)
    yield "two involutions", L, ones-w*ones[:1, :]-ones[:, :1]*w.T+2*h
    yield "invariant", L, x*y.T+y*x.T+2*(z*w.T+w*z.T)+3*h
    yield "three involutions", L, x*y.T+y*x.T+3*h
    yield "five involutions", L, x*x.T+4*h


def configurations():
    zero, inf = (0, 1), (1, 0)

    def points(*xs):
        return [(t, 1) for t in xs]

    z3, z4, z5 = (sp.QQ.cyclotomic_field(n).unit for n in (3, 4, 5))
    yield [inf]+points(0, 1, 3, 11)
    yield points(0, 1, -1, 3, -3)
    yield [zero]+points(1, -1, z4, -z4)
    yield [zero, inf]+points(1, z3, z3**2)
    yield points(*(z5**i for i in range(5)))
    yield [zero, inf]+points(1, -1, z4, -z4)
    yield [zero, inf]+points(1, -1, 2, -2)
    yield points(1, -1, 2, 5, -2, -5)
    yield [zero, inf]+points(1, 3, 7, 11)


if __name__ == "__main__":
    for name, L, Q in examples():
        assert smooth_branch(L, Q), name
        print(name, bielliptic_count(Q), sum(m.count for m in marks(L, Q)))
    for config in configurations():
        order, sizes = orbit_sizes(config)
        print(len(config), order, len(sizes), sizes)
