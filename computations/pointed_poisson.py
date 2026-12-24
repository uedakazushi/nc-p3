"""Recover pointed Weierstrass cubics from global Poisson tensors on G_n."""

from itertools import combinations, product

import sympy as sp
from flint import fmpz_mat

from interpolation_pencil import marks


def alternating(n, formula):
    return sp.Matrix(n, n, lambda i, j: 0 if i == j else
                     (formula(i, j) if i < j else -formula(j, i)))


def normalize(c, i=0):
    return sp.Matrix(c.rows, c.cols, lambda j, k: c[j, k]+c[i, j]-c[i, k])


def pair_squares(c):
    """Left inverse of the sum over the three pairs of a triple."""
    n = c.rows
    if c.shape != (n, n) or n < 5 or c != -c.T:
        raise ValueError('Expected an alternating matrix on at least five letters')
    totals = sp.zeros(n)
    for i, j, k in combinations(range(n), 3):
        value = (c[i, j]+c[j, k]+c[k, i])**2
        for a, b in ((i, j), (j, k), (k, i)):
            totals[a, b] += value
            totals[b, a] += value
    all_sums = sum(totals)/(3*n-6)
    row = [(sum(totals[i, :])-all_sums)/(2*n-6) for i in range(n)]
    u = sp.Matrix(n, n, lambda i, j: (totals[i, j]-row[i]-row[j])/(n-4)
                  if i != j else 0)
    for i, j, k in combinations(range(n), 3):
        if (c[i, j]+c[j, k]+c[k, i])**2 != u[i, j]+u[j, k]+u[k, i]:
            raise ValueError('Jacobi identity failed')
    return u


def recover(c):
    n = c.rows
    u = pair_squares(c)
    a = normalize(c)
    x = list(u[0, :])
    b = sp.Matrix(n, n, lambda i, j: a[i, j]*(x[i]-x[j]))
    y = [0]
    for i in range(1, n):
        j, k = [j for j in range(1, n) if j != i][:2]
        y.append((b[i, j]+b[i, k]-b[j, k])/2)
    A = a[1, 2]*(y[1]-y[2])-x[1]**2-x[1]*x[2]-x[2]**2
    B = y[1]**2-x[1]**3-A*x[1]
    for i, j in combinations(range(1, n), 2):
        assert b[i, j] == y[i]+y[j]
        assert a[i, j]*(y[i]-y[j]) == x[i]**2+x[i]*x[j]+x[j]**2+A
    assert all(y[i]**2 == x[i]**3+A*x[i]+B for i in range(1, n))
    return (A, B), tuple(zip(x[1:], y[1:]))


def smooth(n):
    p = [None]+marks((n+1)//2)[:n-1]

    def slope(i, j):
        if i == 0:
            return 0
        x, y = p[i]
        u, v = p[j]
        if x == u:
            assert v == -y
            return (3*x**2-25)/(2*y)
        return (y+v)/(x-u)

    return alternating(n, slope), tuple(p[1:])


def boundary(groups, lam):
    """Positive labels distinguish positions within an individual component."""
    pts = [(i, j+1) for i, count in enumerate(groups) for j in range(count)]

    def entry(a, b):
        i, u = pts[a]
        j, v = pts[b]
        if i != j:
            return lam
        return sp.Rational(lam*(u+v) if lam else 1, u-v)

    return alternating(len(pts), entry)


def jacobi_rank(n):
    """Rank of all threefold alternating differences on disjoint pairs."""
    triples = {I: j for j, I in enumerate(combinations(range(n), 3))}
    rows = []
    for pairs in combinations(combinations(range(n), 2), 3):
        if len(set().union(*pairs)) != 6:
            continue
        row = [0]*len(triples)
        for bits in product((0, 1), repeat=3):
            I = tuple(sorted(p[b] for p, b in zip(pairs, bits)))
            row[triples[I]] = (-1)**sum(bits)
        rows.append(row)
    return len(rows), len(triples)-fmpz_mat(rows).rank()


def symbolic_check():
    c = sp.zeros(4)
    for i, j in combinations(range(4), 2):
        c[i, j] = sp.Symbol(f'a{i}{j}')
        c[j, i] = -c[i, j]

    def t(i, j, k):
        a, b, h = c[i, j], c[j, k], c[k, i]
        return -a*b-b*h-h*a

    def value(i, j):
        k, l = sorted(set(range(4))-{i, j})
        return c[i, j]*(t(i, k, l)-t(j, k, l))

    assert sp.expand(value(0, 1)+value(2, 3)-value(0, 2)-value(1, 3)) == 0
    x, z, w, y, u, v = sp.symbols('x z w y u v')
    a, b, h = (y+u)/(x-z), (u+v)/(z-w), (v+y)/(w-x)
    det = (y*y-x**3)*(z-w)+(u*u-z**3)*(w-x)+(v*v-w**3)*(x-z)
    assert sp.cancel((a*b+b*h+h*a+x+z+w)*(x-z)*(z-w)*(w-x)-det) == 0


def main():
    symbolic_check()
    for n in (7, 8, 12):
        c, p = smooth(n)
        ab, pts = recover(c)
        assert p == pts
        print('smooth', n, ab)
    for lam in (3, 0):
        for groups in ((8,), (3, 2, 3), (1,)*8):
            print('boundary', lam, groups, recover(boundary(groups, lam))[0])
    print('alternating tests, nullities', [jacobi_rank(n) for n in (7, 8, 9)])


if __name__ == '__main__':
    main()
