"""Four elliptic poles, three frames and the Igusa quartic."""

from itertools import combinations, product

import sympy as sp


def reflection(a):
    c = sp.Rational(1, 2)*sum(a)
    return tuple(x-c for x in a)


def igusa(a):
    b = tuple(t*t for t in a)
    u = sum(t*t for t in b)
    v = [b[0]*b[i]+b[i % 3+1]*b[(i+1) % 3+1] for i in range(1, 4)]
    x = (u-6*sum(v), -2*u+24*sp.prod(a), -2*u-24*sp.prod(a))
    return x+tuple(u+6*sum(v)-12*w for w in v)


def signed_sums(a):
    return [a[0]+sum(t*e for t, e in zip(a[1:], signs))
            for signs in product((-1, 1), repeat=3)]


def check_quartic():
    a = sp.symbols('a:4')
    z = igusa(a)
    assert sp.expand(sum(z)) == 0
    assert sp.expand(4*sum(v**4 for v in z)-sum(v*v for v in z)**2) == 0
    for b, p in [(reflection(a), (2, 1, 0, 3, 4, 5)),
                 ((-a[0], *a[1:]), (0, 2, 1, 3, 4, 5)),
                 ((a[1], a[0], a[3], a[2]), tuple(range(6))),
                 ((a[0], a[3], a[1], a[2]), (0, 1, 2, 5, 3, 4))]:
        assert all(sp.expand(x-z[i]) == 0 for x, i in zip(igusa(b), p))
    delta = (z[0]-z[1])*(z[0]-z[2])*(z[1]-z[2])
    assert sp.expand(delta-432*sp.prod(a)*sp.prod(signed_sums(a))) == 0


def division_discriminant():
    A, B, X, t = sp.symbols('A B X t')
    psi = 3*X**4+6*A*X**2+12*B*X-A**2
    target = -6912*(4*A**3+27*B**2)*(4*A**3+27*(B-4*t**3)**2)
    assert sp.expand(sp.discriminant(psi-t*sp.diff(psi, X), X)-target) == 0
    return target


def elem(x, j):
    return sum(sp.prod(part) for part in combinations(x, j))


def boundary(z):
    return 16*elem(z, 5)-8*elem(z, 2)*elem(z, 3)


def segre(z):
    p2 = sum(v*v for v in z)
    e3 = elem(z, 3)
    return tuple(4*v**3-p2*v-2*e3 for v in z)


def polar(u):
    mean = sum(x*x for x in u)*sp.Rational(1, 6)
    return tuple(x*x-mean for x in u)


def stratum(a):
    z = igusa(a)
    if boundary(z):
        return 'genus 2'
    if any(segre(z)):
        return 'two elliptic curves'
    return 'one elliptic curve'


def check_boundary():
    # Multiply as polynomials so that degree twenty needs few intermediates.
    a = sp.symbols('a:4')
    z = tuple(sp.Poly(v, *a) for v in igusa(a))
    b = tuple(sp.Poly(t*t, *a) for t in a)
    value = -2**10*3**5*sum(b)
    for i in (1, 2, 3):
        j, k = i % 3+1, (i+1) % 3+1
        value *= (b[0]+b[i]-b[j]-b[k])*(b[0]*b[i]-b[j]*b[k])
    assert boundary(z) == value
    u = segre(z)
    assert all(6*x*x-sum(y*y for y in u) == 6*value*t for x, t in zip(u, z))


if __name__ == '__main__':
    check_quartic()
    check_boundary()
    print(division_discriminant())
    for a in [(1, 2, 4, 8), (sp.sqrt(-3), 1, 1, 1)]:
        print(a, igusa(a))
    for a in [(1, 2, 4, 9), (1, 2, 4, 8), (1, sp.I, 2, 2*sp.I)]:
        print(a, stratum(a))
