"""Ten splittings of six marks and the equations of their stable models."""
from collections import Counter
from fractions import Fraction
from itertools import combinations

from sympy import expand, symbols


A, B, U, V, a, b, c, d, t, u, v = symbols('A B U V a b c d t u v')
LABELS = frozenset(range(6))


def distribution(side):
    x, y, z = (sum(i//2 == j for i in side) for j in range(3))
    if x == 0:
        x, y, z = (2-x, 2-y, 2-z)
    return x, max(y, z), min(y, z)


def counts():
    return Counter(distribution(s) for s in combinations(sorted(LABELS), 3)
                   if 0 in s)


def planes():
    return ((U**2-a*B**2-d*A**2+a*d*t**4*V**2) *
            (V**2-c*B**2-b*A**2+b*c*t**4*U**2))


def identities():
    f = planes()
    subst = {A: t**2*u*v, B: 1, U: u, V: v}
    yield f.xreplace(subst) - (
        (u**2-a)*(v**2-c)*(1-b*t**4*u**2)*(1-d*t**4*v**2))
    yield f.xreplace({A: 0, t: 0}) - (U**2-a*B**2)*(V**2-c*B**2)
    yield f.xreplace({B: 0, t: 0}) - (V**2-b*A**2)*(U**2-d*A**2)
    yield f.xreplace({A: 0, B: 0, t: 0}) - U**2*V**2
    yield f.xreplace({U: -U, V: -V})-f
    yield f.xreplace({U: V, V: U, a: c, c: a, b: d, d: b})-f
    yield f.xreplace({A: B, B: A, U: V, V: U, a: b, b: a, c: d, d: c})-f
    lines = (u**2-a)*(u**2-c)*(v**2-b)*(v**2-d)
    yield lines.subs(v, 1/(t**2*u))*(t**2*u)**4 - (
        (u**2-a)*(u**2-c)*(1-b*t**4*u**2)*(1-d*t**4*u**2))


def log_discrepancy(weight):
    return 2-Fraction(1, 2)-1-weight


if __name__ == '__main__':
    for eq in identities():
        assert expand(eq) == 0
    print(sorted(counts().items()))
    print('Equations:', len(list(identities())))
    for e in [Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), 1]:
        print(e, log_discrepancy(e))
