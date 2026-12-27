"""Exact checks on the (2,3) K3 pencil, including all candidate residual lines."""
from collections import Counter
from itertools import combinations

from sympy import Rational, expand, factor, hessian, resultant, sqrt, symbols

A, T, V, W, Z, R = symbols("a T V W Z R")
L = V + W + Z
M = V*W + W*Z + Z*V
Q = (64*(R**2 + A*(L + A**2*T)*R + A**2*M)
     + A**4*T*T - 2*A*A*T*L + L*L - 4*M - 24*A*T*R
     - T*(A*A*T + L)/2 + T*T/8)


def substitution():
    t, v, w, z = symbols("t v w z")
    u = A*t
    r = (u+v+w+z, u+v-w-z, u-v+w-z, u-v-w+z, t)
    p2, p4, p6 = (sum(x**d for x in r) for d in (2, 4, 6))
    q = Q.subs({T: t*t, V: v*v, W: w*w, Z: z*z, R: v*w*z/t})
    return expand(8*p6 - 6*p2*p4 + p2**3 - 24*t*t*q)


def infinity():
    point = {T: 0, V: 0, W: 1, Z: 1, R: -A}
    return (expand(Q.subs({T: 0, V: 0}) - (8*R + 4*A*(W+Z))**2
                   - (1-16*A**2)*(W-Z)**2),
            expand((Q.diff(T) + A*A*Q.diff(V)).subs(point)))


def residual_lines():
    # T nonzero. R zero gives a plane conic. Otherwise V=cT, W=dR,
    # Z=eR with cde=1. Eliminate d+e then c after clearing denominators.
    c, d, e, s = symbols("c d e s")
    det = hessian(Q.subs({R: 0, V: 0}), (T, W, Z)).det()
    one = expand(Q.subs({V: c*T, W: d*R, Z: e*R}))
    p = one.coeff(T, 2)
    q = one.coeff(T, 1).coeff(R, 1).subs(e, s-d).expand()
    r = one.coeff(R, 2).subs(e, s-d).expand()
    r = expand(c*r.subs(d**2, d*s - 1/c))
    assert not any(form.has(d, e) for form in (p, q, r))
    return factor(det), factor(resultant(p, resultant(q, r, s), c))


def factors(a):
    return ([a*a + Rational(1, 4) + e*sqrt(16*a*a - 1)/4 for e in (1, -1)]
            + [a*a + Rational(3, 16) + e*a for e in (1, -1)])


def directions():
    a = Rational(5, 16)
    coords = []
    for k, length in enumerate(factors(a)):
        for i in range(3):
            point = [(Rational(1, 16) if k >= 2 else 0)
                     + (length if i == j else 0) for j in range(3)]
            point.append(0 if k < 2 else (-a + (2*k-5)*Rational(1, 2))/16)
            coords.append(point)
    q = Q.subs({T: 1, A: a})
    g = V*W*Z - R*R
    variables = (V, W, Z, R)
    for point in coords:
        subs = dict(zip(variables, point))
        assert q.subs(subs) == g.subs(subs) == 0
        for i, j in combinations(variables, 2):
            minor = q.diff(i)*g.diff(j) - q.diff(j)*g.diff(i)
            assert minor.subs(subs) == 0
    values = Counter()
    for p, q in combinations(coords, 2):
        diff = [x-y for x, y in zip(p, q)]
        scale = next(v for v in diff if v)
        values[tuple(v/scale for v in diff)] += 1
    return Counter((int(d[3] != 0), n) for d, n in values.items())


def power_sums():
    return [expand(sum(x**n for x in factors(A))) for n in (1, 2, 3)]


if __name__ == "__main__":
    print(substitution(), infinity())
    print(residual_lines())
    print(directions(), power_sums())
