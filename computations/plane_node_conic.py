"""Tangent directions in the one-double-point model on a Veronese conic."""
import sympy as sp

z = sp.Symbol("z")


def tangent(others):
    """Projective direction [X:Z] for the center [0:1:0]."""
    f = sp.Poly(sp.prod(z-r for r in others), z)
    return sp.Matrix([f.nth(3), -f.nth(1)])


def matrix(roots):
    pairs = [(sp.Matrix([1, x*x]), tangent(roots[:i]+roots[i+1:]))
             for i, x in enumerate(roots)]
    rows = []
    for (x, z0), (p, q) in pairs:
        rows.append([q*x+p*z0, q*z0, -p*x])
    kernel = sp.Matrix(rows).nullspace()
    assert len(kernel) == 1
    a, b, c = kernel[0]
    return sp.Matrix([[a, b], [c, -a]]), pairs



if __name__ == "__main__":
    involution, pairs = matrix([1, 2, 3, 4, 5])
    print("involution", involution.tolist())
    print("pairs", [(tuple(a), tuple(b)) for a, b in pairs])
