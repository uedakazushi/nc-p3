"""Exact affine ranks for the five planar restrictions, and the exceptional limit."""
import sympy as sp

t, x, y, e = sp.symbols("t x y e")
u = (t, x, y)
m = (t*t, x*x, y*y, t*x, x*y, t*y)


def differential(h):
    return sp.Matrix([sp.diff(h, v) for v in u])


def logarithmic(forms, residues):
    return sum((r * sp.prod(forms[:i] + forms[i+1:]) * differential(h)
                for i, (r, h) in enumerate(zip(residues, forms))), sp.zeros(3, 1))


def exceptional(X):
    B = sp.Matrix.hstack(sp.Matrix(X), sp.Matrix([(4*j-5)*h for j, h in enumerate(X)]),
                         sp.Matrix([0] + X[:-1]))
    return sp.Matrix([B.row_join(sp.Matrix([sp.diff(h, v) for h in X])).det()
                      for v in u])


def rank(name, func, values, expected):
    columns = []
    for j in range(len(values)):
        a = values.copy()
        a[j] += e
        form = func(a)
        assert sp.expand(sp.Matrix(u).dot(form)) == 0
        polys = [sp.Poly(h.expand().coeff(e, 1), *u, domain=sp.QQ) for h in form]
        columns.append([p.coeff_monomial(t**i*x**j*y**(3-i-j))
                        for p in polys for i in range(4) for j in range(4-i)])
    r = sp.Matrix(columns).rank()
    print(name, r)
    assert r == expected


def lines(a):
    return [sum(c*h for c, h in zip(a[j:j+3], u)) for j in range(0, len(a), 3)]


def quad(a):
    return sum(c*h for c, h in zip(a, m))


def rational(f, g, d):
    return d*g*differential(f) - f*differential(g)


def central(a):
    h = sum(b*t**i*x**j*y**(3-i-j)
            for b, (i, j) in zip(a[3:], [(i, j) for i in range(4) for j in range(4-i)]))
    return rational(lines(a[:3])[0], h, 3)


def limit():
    z = sp.Symbol("z")
    X = sp.Matrix([t+x, y+z, t, y])
    inverse = X.jacobian((t, x, y, z)).inv()
    d = inverse * sp.diag(-5, -1, 3, 7) * X
    n = inverse * sp.Matrix([0, *X[:3]])
    f = ((d[3]*n - n[3]*d).subs(z, 0)).expand()
    assert f == sp.Matrix([-8*y*y-3*x*t, 8*t*x+5*x*x+8*y*y, -8*t*y-7*x*y, 0])
    scaled = sp.diag(1, 1/e, 1/e, 1)*f.subs({x: e*x, y: e*y})
    assert scaled.expand().subs(e, 0) == sp.Matrix([0, 8*t*x, -8*t*y, 0])


if __name__ == "__main__":
    v = [1, 2, -3, 5, 2, 1, 4, 1, 2, 3, -5, 2]
    rank("L", lambda a: logarithmic(lines(a[:12]), a[12:]+[-sum(a[12:])]),
         v+[1, 2, 4], 11)
    rank("Q", lambda a: logarithmic(lines(a[:6])+[quad(a[6:12])],
                                    [a[12], -a[12]-2*a[13], a[13]]), v+[1, 3], 11)
    rank("N", lambda a: rational(quad(a[:6]), quad(a[6:]), 1), v, 9)
    rank("P", central, v+[7], 11)
    rank("E", lambda a: exceptional(lines(a)), v, 10)
    limit()
    print("exceptional restriction and linearization OK")
