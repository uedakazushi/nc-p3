"""The Cayley contraction, a weighted blowup and its cuspidal discriminant."""
from itertools import combinations
from sympy import discriminant, expand, factor, prod, symbols

a, b, c, x, y, z, h, t, p, q = symbols("a b c X Y Z H T p q")


def symmetric(seq, d):
    return sum(prod(s) for s in combinations(seq, d))


def contraction():
    seq = (a, b, c, -a-b-c)
    u, r, w = [symmetric(seq, i) for i in (2, 4, 3)]
    v = [prod(seq[j] for j in range(4) if i != j) for i in range(4)]
    return tuple(expand(symmetric(v, i+1)-s) for i, s in enumerate((w, r*u, 0, r**3)))


def curve():
    f = t**4-h*t**3+y*t**2+z
    return expand(discriminant(f, t).subs(h**2, x)/z)


def cusp():
    return factor(discriminant(curve(), z))


def contact():
    return expand(curve().subs({x: 1, y: p, z: p**3*q})).coeff(p, 3)


if __name__ == "__main__":
    print("Symmetric restriction", contraction())
    print("Discriminant after removing the line", curve())
    print("Branch", cusp())
    print("Contact coefficient", contact())
