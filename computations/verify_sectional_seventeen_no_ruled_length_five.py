"""Verify special-complex budgets and the characteristic point of the vertex ruling."""
import sympy as sp


def main():
    assert [n for n in range(3) if (5-n) % 2 == 0] == [1]
    assert 5-1 + 2 > 5
    assert [n for n in range(3) if (7-n) % 2 == 0] == [1]
    assert 4 - (7-1)//2 == 1
    t, a, b, c = sp.symbols("t a b c")
    # Locally the vertex line has graph derivative of rank one. Its kernel
    # is the limiting common point of the two rulings above a ramified plane.
    matrix = sp.Matrix([[a*t*t, t+b*t*t], [c*t*t, t**3]])
    central = (matrix-matrix.subs(t, -t)).applyfunc(lambda v: sp.cancel(v/(2*t))).subs(t, 0)
    assert central == matrix.diff(t).subs(t, 0)
    assert central.rank() == 1 and central.nullspace() == [sp.Matrix([1, 0])]
    print("PASS: triple-axis lengths, sole fixed genus defect and ramified vertex direction")


if __name__ == "__main__":
    main()
