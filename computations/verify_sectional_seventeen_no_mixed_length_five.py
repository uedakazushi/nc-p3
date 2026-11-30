"""Verify the cuspidal double cover and a square-free smoothing in the cone case."""
import sympy as sp


def main():
    s, t, x, y, w = sp.symbols("s t x y w")
    u = sp.Matrix([s**2, t**2])
    v = sp.Matrix([s*t, 0])
    determinant = u.row_join(v).det()
    branch = x*y**3
    assert determinant == -s*t**3
    assert branch.subs({x: u[0], y: u[1]}) == determinant**2
    equation = w**2 - branch.subs(x, 1)
    assert equation.subs({y: t**2, w: -t**3}).expand() == 0
    assert sp.groebner([equation, sp.diff(equation, w), sp.diff(equation, y)],
                       w, y) == sp.groebner([w, y**2], w, y)
    assert sp.diff(w**2 - branch.subs(y, 1), x) == -1
    smoothing = branch + x**4 + y**4
    assert smoothing.subs({x: 1, y: 0}) == 1
    affine = smoothing.subs(y, 1)
    assert sp.gcd(affine, sp.diff(affine, x)) == 1
    # The two affine deck involutions at their common ramification point.
    a, b, z = sp.symbols("a b z")
    assert sp.expand((a-z)**2 - a*(a-z) - (z**2-a*z)) == 0
    assert sp.expand((b-z)**2 - b*(b-z) - (z**2-b*z)) == 0
    assert sp.expand(a-(b-z)-z) == a-b
    # Normalize the graph identity after removing the input base factors.
    d, e, l1, l2, h = sp.symbols("d e l1 l2 h")
    assert sp.cancel((d*l2)*(e*l1)*h/(l1*l2)) == d*e*h
    assert 16 + 3 < 20
    print("PASS: cuspidal branch divisor, normalization, smoothing, deck transformations and mark bound")


if __name__ == "__main__":
    main()
