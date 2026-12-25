"""Cubic surface determined by two opposite quadratic maps on skew lines."""
import sympy as sp

x, u, y, v = sp.symbols("x u y v")
coordinates = (x, u, y, v)
A, B, s, t = sp.symbols("A B s t")


def cubic(r, q):
    return sp.expand(r[0]*v-r[1]*y+q[0]*u-q[1]*x)


def gradient(f, point):
    sub = dict(zip(coordinates, point))
    return tuple(f.diff(i).subs(sub) for i in coordinates)


def line_equation(f):
    return sp.expand(f.subs({x: A, u: A*s, y: B, v: B*t}))


def smooth():
    return cubic((x*x, u*u), (y*y, v*v))


def singular():
    return cubic((x*x, u*u), (4*y*y, v*v+3*y*y))


if __name__ == "__main__":
    print("join of two points", line_equation(smooth()))
    print("finite fixed points", sp.factor(s**4-s))
    print("Eckardt tangent section", sp.factor(smooth().subs(v, 0)))
    print("singular gradient", gradient(singular(), (2, 2, 1, 1)))
