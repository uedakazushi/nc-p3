"""The three projected gluing positions and the admissible affine line."""
import sympy as sp

x, d, v = sp.symbols("x d v")


def cubic(x, d, v):
    return x*(x-1)**2+d*(v*v*(x-1)**2+2*v*x*(x-1)+2*x)


def double_points(d, v):
    return d*(v+2)**2+2


def auxiliary(d, v):
    return d*d*v**4+2*d*d*v**3-d*d*v*v+2*d*v*v-6*d*v+2*d+1


def eliminate():
    s = d*(1-2*v)/(d*v**2-1)
    p = sp.cancel(1+v*s)
    l = -d/s**2
    b2 = sp.cancel(l-1-s*l)
    assert sp.cancel(d*(2*v-1)**2*b2+auxiliary(d, v)) == 0
    left = ((x-l)*(x-1+p)+p*b2*x)**2
    q = (left-b2*x*(x*x+(d-2)*x+1))/(x-l)
    return sp.cancel(q-cubic(x, d, v))


def collisions():
    f = cubic(x, d, v)
    b = auxiliary(d, v)
    c = double_points(d, v)
    return (sp.expand(sp.discriminant(f, x)+4*d*c*b),
            sp.factor(sp.resultant(b, c, v)))


if __name__ == "__main__":
    print("cubic discrepancy", eliminate())
    print("discriminant discrepancy, resultant", collisions())
    print("two exceptional cubics", [sp.factor(cubic(x, -sp.Rational(1, 2), i))
                                     for i in (0, -4)])
