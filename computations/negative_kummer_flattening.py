"""Canonical sign, simultaneous four-point chart and minimal flattening."""
import sympy as sp

a, b, r, x, k, h = sp.symbols('a b r x k h')
s, t, A, B, C, L = sp.symbols('s t A B C L')


def quadric(a, b):
    return (a+b)/(a-b), 2/(a-b), -2*a*b/(a-b)


def transform(x, r, k):
    return (x-1)/(x-r), 1/r, (1-r)**2/(r*k)


def base(r, k):
    U = (1+r)/2-(k+(1-r)**2/k)/4
    return (r+1)/(r-1), U/(r-1)


def checks():
    y, r1, k1 = transform(x, r, k)
    for u, v in zip(transform(y, r1, k1), (r/x, r, k)):
        yield u-v
    for u, v in zip(base(r, k), base(r1, k1)):
        yield u+v
    for f, g, factor in zip(quadric(a, b), quadric(sp.I*b, sp.I*a),
                            [-1, sp.I, -sp.I]):
        yield f*factor-g
    # The residue dJ wedge dl/l changes sign.
    yield sp.Matrix([-a, sp.I*b]).jacobian([a, b]).det()/sp.I+1
    yield h*(1+(-1/h)/sp.I)-sp.I*(1+h/sp.I)
    yield (A*C-B**2).subs({B: A*L, C: A*L**2})
    yield (A*C-B**2).subs({B: C*L, A: C*L**2})


def ideal_square():
    relation = [A*C-B**2]
    return [sp.groebner(relation+generators, A, B, C)
            for generators in ([A**2, A*B, B**2], [A**2, A*B, A*C])]


def strict_transform():
    # On the chart B=A*L and C=A*L**2 remove torsion supported over A=0.
    w = sp.Symbol('w')
    g = sp.groebner([s**2-A, s*t-A*L, t**2-A*L**2, w*A-1], w, t, s, A, L,
                    order='lex')
    return [f for f in g if not f.has(w)]


if __name__ == '__main__':
    eq = [sp.cancel(f) for f in checks()]
    assert not any(eq)
    print('identities:', len(eq))
    first, second = ideal_square()
    assert first == second
    print('square:', list(first))
    print('strict:', strict_transform())
