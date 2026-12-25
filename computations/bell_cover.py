"""The two Kummer maps in the discriminant curve of the split Bell family."""
from itertools import permutations

from sympy import cancel, discriminant, expand, factor, symbols

if __package__:
    from .bell_quaternion import A, B, C, D, U, coefficients, discriminant as determinant
else:
    from bell_quaternion import A, B, C, D, U, coefficients, discriminant as determinant


t, s, z = symbols("t s z")
V = 2-U


def cover():
    affine = {A: 1, B: t, C: 1, D: s}
    f, g, _ = [expand(k.subs(affine)) for k in coefficients()]
    h = cancel(determinant().subs(affine)/(4*(U-1)))
    assert expand(h-s*(t*t+U*U)+t*(s*s+V*V)) == 0
    assert expand(s*f-t*(s+V)**2-h) == 0
    assert expand(t*g-s*(t+U)**2+h) == 0
    return h


def pairs():
    return ((-2*U, 2*U), (-2*V, 2*V))


def ratios():
    def values(a, b):
        for x, y in permutations(a):
            for z0, z1 in permutations(b):
                yield factor((x-z0)*(y-z1)/((x-z1)*(y-z0)))
    a, b = pairs()
    return set(values(a, b)) | set(values(b, a))


def collisions():
    return factor(cover().subs(U, 2)), factor(
        determinant(double=True).subs({A: 1, B: t, C: 1, D: s}))


if __name__ == "__main__":
    print("curve", factor(cover()))
    print("branch", [factor(discriminant(z*z-u*z+c*c, z))
                     for c in (U, V) for u in [symbols("ell")]])
    print("cross ratios", sorted(map(str, ratios())))
    print("boundary in the finite chart", collisions())
