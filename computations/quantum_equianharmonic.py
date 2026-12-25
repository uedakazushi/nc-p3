"""Two pencils of cubics with prescribed simple ramification over C."""
from sympy import Matrix, Poly, cancel, diff, expand, rem, resultant, symbols

t, d, x, y = symbols("t d x y")


def reduce_d(expr):
    return expand(rem(expr, 3*d**2+1, d))


def numerator(scale):
    return t*(t**2+3*scale)


def denominator(scale):
    return t**2+scale


def wronskian():
    a, b, c = symbols("a b c")
    u = t**3 + a*t+b
    v = t**2+c*t+d
    return Poly(expand(diff(u, t)*v-u*diff(v, t)), t).all_coeffs()


def vertical_jets():
    def jet(q):
        return Poly(rem(denominator(d)*diff(q, t)-4*t*q, t**4-1, t), t)
    return Matrix(4, 7, lambda i, j: jet(t**j).nth(i))


def pullbacks():
    def quadratic(k):
        return Poly(numerator(d)**k * denominator(d)**(2-k), t)
    return Matrix(7, 3, lambda i, j: quadratic(j).nth(i))


def cusp_curve():
    p = numerator(d)-x*denominator(d)
    q = numerator(-d)-y*denominator(-d)
    return reduce_d(resultant(p, q, t)*3/4)


def diagonal():
    return cancel(numerator(d)/denominator(d)-numerator(-d)/denominator(-d))


if __name__ == "__main__":
    print("Wronskian coefficients", wronskian())
    print("Jet minor", reduce_d(vertical_jets()[:, :4].det()))
    print("Four-cuspidal (3,3)", cusp_curve())
    print("Diagonal", diagonal())
