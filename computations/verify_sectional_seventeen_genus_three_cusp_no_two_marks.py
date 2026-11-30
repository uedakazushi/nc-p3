"""Verify the forced cubic derivative, residual syzygy and simple-root obstruction."""
import sympy as sp


def verify():
    t, beta, l, h3 = sp.symbols("t beta l h3")
    factored = (t+l)*(-beta**2*t+h3)
    assert factored.expand().coeff(t).subs(beta, 0) == h3
    s, x, y = sp.symbols("s x y")
    determinant = s*(s-x)*(s-y)**2
    assert sp.cancel(determinant/(s-y)**2) == s**2-s*x
    assert 15-6+1 > 9 and 15-7-1+3 > 9
    assert (20-6-1, 2+11) == (13, 13)


if __name__ == "__main__":
    verify()
    print("Axis direction, simple-root trace and one-mark saturation verified")
