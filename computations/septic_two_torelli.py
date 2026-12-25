"""A simple gluing solution separating the seven pencil values over F_101."""
from itertools import combinations
import sympy as sp

from septic_two_halves import affine, quotient, ratio

P = 101
T = (0, 0)
TORSION = [None, T, (21, 0), (77, 0)]
ELL = (8, 56)
M = (36, 22)
A = [(1, 45), (2, 27), (14, 35)]
R = [None, T, (51, 69), (89, 56)]
Z = [(2, 74), (83, 77)]


def inv(n):
    return pow(n, -1, P)


def on_curve(c):
    if c is None:
        return True
    x, y = c
    return (y*y-x**3-3*x*x-x) % P == 0


def neg(c):
    return (c[0], -c[1] % P) if c else None


def slope(c):
    x, y = c
    return (3*x*x+6*x+1)*inv(2*y) % P


def add(c, d):
    if c is None or d is None:
        return c or d
    x, y = c
    u, v = d
    if x == u and (y+v) % P == 0:
        return None
    b = slope(c) if x == u else (y-v)*inv(x-u) % P
    h = (b*b-x-u-3) % P
    return h, (b*(x-h)-y) % P


def twice(z):
    return add(z, z)


def projection(c, e):
    if c is None or c == e:
        return 1, 0
    x, y = c
    v, w = e
    k = w*inv(v) % P
    if x == v:
        return (slope(c)+k) % P, 1
    return (y+k*x)*inv(x-v) % P, 1


def checks():
    assert all(on_curve(c) for c in TORSION + [ELL, M] + A + R + Z)
    assert all(twice(c) is None for c in TORSION)
    assert len(set(R + Z)) == 6 and len(set(A + [add(c, T) for c in A] + R[:2])) == 8
    assert twice(add(add(A[0], A[1]), A[2])) != twice(add(ELL, M))
    assert add(add(R[0], R[1]), add(R[2], R[3])) == twice(ELL)
    assert add(*Z) == M
    for c in R[1:]:
        r = affine(projection(c, ELL), P)
        assert (r*r-c[0]+16*r) % P == 0
    for c in Z:
        s = affine(projection(c, M), P)
        assert (1+10*s) % P == 0
    return [(c, d) for c, d in combinations(R, 2) if add(c, neg(d)) in TORSION]


def residue(value):
    n, d = sp.fraction(sp.cancel(value))
    return int(n)*inv(int(d)) % P


def evaluations():
    x, y, u, v, t, gamma = sp.symbols("x y u v t gamma")
    r = (y+sp.Rational(ELL[1], ELL[0])*x)/(x-8)
    s = (y+(v/u)*x)/(x-u)
    f = ((r*r-x+16*r)*(1+t*s)**2
         -(sp.Rational(1, 8)-8*r*r/x+16*r)*(u*s+t)**2/u
         -gamma*(8*r*r-u*s*s))
    du = f.diff(u)+f.diff(v)*(3*u**2+6*u+1)/(2*v)
    rows = []
    for i, j in A:
        data = {x: i, y: j, u: M[0], v: M[1], t: 10, gamma: 78}
        rows.append([residue(d.subs(data)) for d in (f, du, f.diff(t), f.diff(gamma))])
    return sp.Matrix(rows)


def images():
    return [[projection(c, add(ELL, t)) for c in R+Z] for t in TORSION]


def seven():
    table = images()
    return [ratio(table[0][:4], P)] + [
        quotient(row[:4], row[k], P) for k in (4, 5) for row in table[1:]]


if __name__ == "__main__":
    print("marked pairs", checks())
    matrix = evaluations()
    print("values and differentials", matrix.tolist())
    print("determinant", matrix[:, 1:].det() % P)
    print("projections", [[affine(z, P) for z in row] for row in images()])
    print("seven values", seven())
