"""Discriminants of the marked pencil across the two projective models."""
import sympy as sp

X, s, t, u, v = sp.symbols('X s t u v')
a, b, c, d, j = sp.symbols('a b c d j')


def pencil(f, g):
    return sp.discriminant(u*f+v*g, X)


def second(f, g):
    return sp.factor(sp.discriminant(pencil(f, g).subs(v, 1), u))


def resultant_check():
    p, q = sp.symbols('p q')
    f, g = a*X**2+b*X+c, p*X**2+q*X+j
    return sp.expand(second(f, g)-16*sp.resultant(f, g, X))


def split_pencils():
    return {
        (1, 1, 1): ((X-a)*(X-t*b), (X-c)*(X-t*d)),
        (1, 2, 0): (t*(X-a)*(X-c), (X-t/b)*(X-t/d)),
        (2, 1, 0): ((X-j)*(X-t*a), (X-t*b)*(X-t*c))
    }


def order(f):
    coeffs = sp.Poly(f, t)
    return min(k for (k,), x in coeffs.terms() if x != 0)


def table():
    for typ, (f, g) in split_pencils().items():
        eq = pencil(f, g)
        k = order(eq)
        lead = sp.factor(sp.expand(eq).coeff(t, k))
        yield typ, k, order(second(f, g))-2*k, lead


def normalized_charts():
    # Blow up the crossing of the two reduced branch divisors.
    z, w = sp.symbols('z w')
    return [sp.cancel((z**2-u*v).subs({z: u*s, v: u*w})/u**2),
            sp.cancel((z**2-u*v).subs({z: v*s, u: v*w})/v**2)]


def exchange(T, H, x):
    return 1/T, 1/H, x/(T*H**2)


def parameters(T, H, x):
    U, V = (T-1)/(T+1), (H-1)/(H+1)
    return U**2, V/U, x*(1+1/(T*H**2))


if __name__ == '__main__':
    assert resultant_check() == 0
    for row in table():
        print(*row)
    print('A1 charts:', normalized_charts())
