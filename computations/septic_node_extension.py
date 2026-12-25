"""A one-node septic and the torus coordinate of its generalized Prym."""
import sympy as sp

x, y, v = sp.symbols("x y v")
b = -sp.Rational(3, 2)


def section(x, y):
    return y*(x**2-1)+(20*x**2-29*x*y)/6


def anti():
    # E: y^2=x^3+b*x^2+x. Translating by (0,0) gives (1/x,-y/x^2).
    f = section(x, y)
    g = x**4*section(1/x, -y/x**2)
    return sp.cancel((f-g)/2)


def example():
    # v=y/x, m=x-1/x, so m^2=(v^2-b)^2-4.
    m = sp.symbols("m")
    a = (20-29*v)/6
    f = m*m-((v*v-b)**2-4)
    poly = sp.Poly(-sp.resultant(f, v*m+a, m), v)
    assert poly.eval(0) != 0
    assert poly.gcd(sp.Poly(f.subs(m, 0), v)).degree() == 0
    simple = poly.exquo(sp.Poly((v-1)**2, v))
    assert simple.is_sqf and simple.eval(1) != 0
    assert -a.subs(v, 1) == sp.Rational(3, 2)
    assert section(2, 2) == 0
    return sp.factor(poly.as_expr())


def normalization():
    # Completed node ring h^2=t^2 embedded in the two branches h=+-t.
    t = sp.symbols("t")
    change = sp.Matrix([[1, t], [1, -t]])
    assert change.det() == -2*t
    assert change.subs(t, 0).rank() == 1
    return change


if __name__ == "__main__":
    print("anti", anti())
    print("residual divisor", example())
    print("index", normalization().det())
