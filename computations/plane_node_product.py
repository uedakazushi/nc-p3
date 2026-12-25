"""Tangent directions on the six-point space fixed by all varying centers."""
import sympy as sp


def constraints():
    x, y, u, v, m = sp.symbols("x y u v m")
    a, b = sp.symbols("a b")
    centers = [(x, y), (u, v)]
    rows = []
    for s, t in centers:
        slope = (b-t)/(a-s)
        rows.append([sp.factor((a-s)**2*sp.diff(slope, i)) for i in (a, b, m)])
    return sp.Matrix(rows), sp.Matrix([[1, a, b], [1, x, y], [1, u, v]])


def verify():
    rows, triple = constraints()
    minor = rows[:, :2].det()
    assert sp.expand(minor-triple.det()) == 0
    assert rows.nullspace() == [sp.Matrix([0, 0, 1])]
    return rows, sp.factor(minor)


if __name__ == "__main__":
    print("directions and determinant", verify())
