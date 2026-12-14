"""Tetrahedral contraction and Hesse identities, over Q and Q[z]/(z²+z+1)."""

from itertools import permutations, product
from math import prod

from sympy import LeviCivita, Matrix, Poly, expand, symbols


def verify():
    a, b, c, z = symbols("a b c z")
    d = a + b
    D = a*b*(a**2+b**2) - d*c**3

    def coefficient(row):
        return {1: c, 2: 0, 3: d/2}[len(set(row))]

    total = 0
    for p in product(list(permutations(range(3))), repeat=4):
        sign = prod(LeviCivita(*v) for v in p)
        total += sign * prod(
            coefficient([p[j][i - (i > j)] for j in range(4) if j != i])
            for i in range(4)
        )
    assert expand(2*total/3 - (a-b)**4 - 8*D) == 0

    def fourier(i, j, k):
        return sum(
            z**(r*i) * (a*z**(((r+1)%3)*j+((r+2)%3)*k)
                       + b*z**(((r+2)%3)*j+((r+1)%3)*k)
                       + c*z**(r*(j+k))) for r in range(3)
        )

    def zero(f):
        assert Poly(f, z).rem(Poly(z*z+z+1, z)).is_zero

    for i, j, k in product(range(3), repeat=3):
        value = 0
        if (i+j+k) % 3 == 0:
            value = a*z**((j+2*k)%3) + b*z**((2*j+k)%3) + c
        zero(fourier(i, j, k)-3*value)
    zero(prod(a+z**j*b+z**k*c for j,k in product(range(3), repeat=2))
         - (a**3+b**3+c**3)**3 + 27*(a*b*c)**3)
    X, Y, Z = symbols("X Y Z")
    m = Matrix([[c*X, b*Z, a*Y], [a*Z, c*Y, b*X], [b*Y, a*X, c*Z]])
    assert expand(m.det() + a*b*c*(X**3+Y**3+Z**3)
                  - (a**3+b**3+c**3)*X*Y*Z) == 0
    v = m.subs({X:a, Y:b, Z:c})
    assert v.row(0) == v.row(1)
    u = v.row(0).cross(v.row(2))
    assert expand(u[1]-u[0]-D) == 0
    print("tetrahedron, Fourier change, discriminant, point matrix and double: OK")


if __name__ == "__main__":
    verify()
