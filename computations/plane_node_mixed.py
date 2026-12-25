"""Match a rank-one limiting Prym to a smooth one on the double-point locus."""
from itertools import permutations
from math import gcd, lcm
from fractions import Fraction

AFFINE = (0, 13, 41, 137)
SMOOTH = (7, 37, 83, 173, 251, 431)
INFTY = (1, 0)


def primitive(v):
    d = gcd(*v)
    if not d:
        return None
    if next(x for x in v if x) < 0:
        d = -d
    return tuple(x//d for x in v)


def bracket(p, q):
    return p[0]*q[1]-p[1]*q[0]


def image(f, p):
    x, y = p
    a, b, c, d, e, k = f
    return primitive((a*x*x+b*x*y+c*y*y, d*x*x+e*x*y+k*y*y))


def conjugate(f, p):
    x, y = p
    a, b, c, d, e, k = f
    alpha, h, gamma = a*e-b*d, a*k-c*d, b*k-c*e
    return primitive((-h*x-gamma*y, alpha*x+h*y))


def kernel(rows):
    """Fraction-free elimination for a one-dimensional kernel."""
    n = len(rows)
    rows = [list(r) for r in rows]
    pivots = []
    for j in range(n+1):
        i = len(pivots)
        sel = next((s for s in range(i, n) if rows[s][j]), None)
        if sel is None:
            continue
        rows[i], rows[sel] = rows[sel], rows[i]
        for k in range(n):
            if k != i and rows[k][j]:
                a, b = rows[i][j], rows[k][j]
                rows[k] = primitive([a*x-b*y for x, y in zip(rows[k], rows[i])]) or [0]*(n+1)
        pivots.append(j)
    if len(pivots) != n:
        return None
    free = next(i for i in range(n+1) if i not in pivots)
    out = [0]*(n+1)
    out[free] = lcm(*(r[p] for r, p in zip(rows, pivots)))
    for p, r in zip(pivots, rows):
        out[p] = -out[free]*r[free]//r[p]
    return primitive(out)


def interpolate(source, target):
    rows = []
    for (x, y), (z, w) in zip(source, target):
        rows.append((x*x*w, x*y*w, y*y*w, -x*x*z, -x*y*z, -y*y*z))
    f = kernel(rows)
    if not f:
        return None
    a, b, c, d, e, k = f
    if (a*k-c*d)**2 == (a*e-b*d)*(b*k-c*e):
        return None
    assert all(image(f, s) == t for s, t in zip(source, target))
    return f


def lift(a, b):
    source = [(x, 1) for x in a]+[INFTY]
    target = [(x, 1) for x in b]
    pi = interpolate(source, target[:5])
    if not pi:
        return
    points = source[:4]+[conjugate(pi, INFTY)]
    assert all(image(pi, x) == y for x, y in zip(points, target))
    r = interpolate(target[:5], points)
    assert r
    if image(r, target[-1]) in points:
        return
    return pi, points, r


def solutions(a=AFFINE, b=SMOOTH):
    for v in permutations(b):
        case = lift(a, v)
        if case:
            yield v, case


def j4(t):
    a, b, c, d = t
    y = Fraction(bracket(a, c)*bracket(b, d), bracket(a, d)*bracket(b, c))
    return 256*(1-y+y*y)**3/(y*y*(1-y)**2)


def verify():
    cases = list(solutions())
    others = [j4(u[:i]+u[i+1:]) for _, (_, u, _) in cases for i in range(4)]
    return len(cases), len(others), len(set(others))


if __name__ == "__main__":
    print("matches, remaining curves, distinct j invariants", verify())
