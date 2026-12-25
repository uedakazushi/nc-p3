"""Reduced Kummer fibers, the anticanonical double plane and the two quotient charts."""
import sympy as sp

a, b, r, t, u, v, x = sp.symbols('a b r t u v x')


def affine(a, b):
    return (a+b)/(a-b), 4/(a-b)**2, 4*a**2*b**2/(a-b)**2


def anticanonical(a, b):
    return a**2-b**2, a**2*b**2, a*b*(a**2+b**2)


def composition(x):
    return (x-1)/(x+1)


def chart(u, v, r, t):
    return (u+v)/(v-u), r*t/(v-u), t*u*v/(v-u)


def invariants():
    T, W, V = anticanonical(a, b)
    J, L, M = affine(a, b)
    yield V**2-W*(T**2+4*W)
    yield L*M-(1-J**2)**2
    yield composition(composition(x))+1/x
    for fun in (anticanonical, affine):
        sign = 1 if fun is anticanonical else -1
        for m, n in zip(fun(sp.I*b, sp.I*a), fun(a, b)):
            yield m-sign*n
    for A, B in zip(affine(1/b, 1/a), (J, M, L)):
        yield A-B
    p, j, n = chart(u, v, r, t)
    yield 4*j*n-(p**2-1)*r*t**2
    for A, B in zip(chart(u/r, v/r, 1/r, r*t), (p, j, n)):
        yield A-B
    for A, B in zip(chart(r/u, r/v, r, t), (-p, -n, -j)):
        yield A-B


def dimensions():
    # Invariants in bidegrees (2,2) and (4,4) under (a,b) -> (i*b,i*a).
    for d in (2, 4):
        basis = [a**i*b**j for i in range(d+1) for j in range(d+1)]
        idx = {m: k for k, m in enumerate(basis)}
        T = sp.zeros(len(basis))
        for k, m in enumerate(basis):
            scale, term = m.xreplace({a: sp.I*b, b: sp.I*a}).as_independent(a, b)
            T[idx[term], k] = scale
        yield len(basis)-(T-sp.eye(len(basis))).rank()


if __name__ == '__main__':
    eq = [sp.cancel(f) for f in invariants()]
    assert not any(eq)
    print('identities:', len(eq))
    print('dimensions:', list(dimensions()))
    print('diagonal:', anticanonical(a, a))
