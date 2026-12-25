"""Projective symmetry and the pair of fixed marked elliptic curves."""
from itertools import permutations
import sympy as sp


def preserving_both():
    a = (1, 2, 5)
    b = tuple(-r for r in a)
    result = []
    for perm in permutations(a):
        equations = sp.Matrix([[x, 1, -x*y, -y] for x, y in zip(a, perm)])
        (coeff,) = equations.nullspace()
        p, q, r, s = coeff
        if all(r*x+s != 0 for x in b) and {(p*x+q)/(r*x+s) for x in b} == set(b):
            result.append(perm)
    return result


def inversion():
    a, b, c = sp.symbols("a b c")
    x = b/a**2
    y = a*c/b**2
    return [sp.cancel(z.subs({a: b/c, b: a/c, c: 1/c}, simultaneous=True)-w)
            for z, w in [(x, y), (y, x)]]


def quotient():
    x, a, b = sp.symbols("x a b")
    f = x**3+a*x**2+b*x
    X = x+a+b/x
    return sp.cancel(f*(1-b/x**2)**2-X*(X**2-2*a*X+a**2-4*b))


def fixed_points():
    h = sp.Symbol("h")
    invariant = 256*(h-3)**3/(h-4)
    return {z: invariant.subs(h, z) for z in sp.solve(4*h/(h-4)-h, h)}


if __name__ == "__main__":
    print("common stabilizer", preserving_both())
    print("inversion and quotient", inversion(), quotient())
    print("Fricke fixed points", fixed_points())
