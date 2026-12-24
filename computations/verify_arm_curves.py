"""Cross-ratio conventions, collisions and two equianharmonic jets."""
from itertools import permutations

import sympy as sp

from arm_curves import _cross, partitions, invariant, kernel, isolated_rows
from split_inverse import recover, key
from split_representatives import I, J, K, Z, X, boundary_blocks, isolated_data, split_edge

kron = sp.kronecker_product


def generic():
    k, lam = sp.symbols('k lam')
    a, c = 1+k, k-1
    t = kron(Z, I)+k*kron(I, Z)+(k*kron(Z, Z)-sp.eye(4))*kron(X, X)
    assert t == sp.Matrix([[a, 0, 0, c], [0, -c, -a, 0], [0, -a, c, 0], [c, 0, 0, -a]])
    m = a*a+c*c
    assert (t*t-m*sp.eye(4)).applyfunc(sp.expand) == sp.zeros(4)
    r, s = (lam-a)/c, -(lam+c)/a
    u, v = ((r*s+1)/(r*s-1))**2, ((r-s)/(r+s))**2
    for expr in [c-a*r-lam*r, -a+c*s-lam*s, u+v-2, v-1-(k*k-1)/(k*k+1)]:
        num, den = sp.cancel(expr).as_numer_denom()
        assert sp.rem(num, lam**2-m, lam) == 0
        assert sp.gcd(den, lam**2-m) == 1
    print('Symbolic eigenlines, U+V=2 and V-1=(k^2-1)/(k^2+1) checked')


def collisions():
    for e in (0, 1):
        t = (K*boundary_blocks(0, e)[0]).T
        p, q = [], []
        for lam in (sp.sqrt(2), -sp.sqrt(2)):
            for v, w in [((1, 1-lam), (1, e*lam/2)), ((1, lam-1), (0, 1))]:
                product = kron(sp.Matrix(v), sp.Matrix(w))
                assert (t*product-lam*product).applyfunc(sp.expand) == sp.zeros(4, 1)
                p.append(v)
                q.append(w)
        assert sp.simplify(_cross(p, range(4))-2) == 0 and _cross(q, range(4)) == 0
    print('Both boundary frames and collisions checked')


def endpoint_sample(d, two=False):
    return ([(0, 1), (1, 0), (1, 1), (1, 1+d)],
            [(0, 1), (1, 0), (0, 1) if two else (1, 1), (1, 1-d)])


def edges():
    cases = [(sp.Rational(1, 2), 0), (-2, 0), (1, 1), (1, 2)]
    for d, triple in cases:
        p, q = endpoint_sample(d, triple == 2)
        b = -sp.sympify(d)**2
        assert invariant(p, q) == (b+1/b, triple)
        for perm in permutations(range(4)):
            assert invariant([q[i] for i in perm], [p[i] for i in perm]) == (b+1/b, triple)
        for part, value in partitions(p, q).items():
            target = key('jordan') if triple == 1 else key('extra', value)
            assert recover(kernel(p, q, part)) == target
        print('Recovered both origins', b, 1/b, 'triple points', triple)


def isolated():
    def norm(m):
        return m.applyfunc(lambda v: sp.expand(sp.simplify(v)))

    for h in (sp.sqrt(-3), -sp.sqrt(-3)):
        w = (h-1)/2
        def g(a):
            c = -sp.S.One/3
            return sp.Matrix([[a*(c-a), c-a], [-a*(c+a), c+a]])
        basis = kron(g(h/3), g(-h/3))
        op = norm(basis*(K*isolated_data(h)[0][0]).T*basis.inv())
        expected = sp.Matrix([[1, w, -1, 0], [0, 0, w, 0], [0, -w*w, -1, 0], [0, w, -1, 1]])
        assert norm(op-expected) == sp.zeros(4)
        edge = split_edge(K*op.T)
        change = kron(sp.diag(I, -J), sp.diag(J, I))
        rel = norm(change.T*edge)
        rows, jet1, jet2 = isolated_rows(w)
        assert rows.rank() == 9
        for jet in (jet1, jet2):
            assert rows.col_join(jet).rank() == 10
        both = rows.col_join(jet1).col_join(jet2)
        assert both.rank() == 10 and norm(both*rel) == sp.zeros(11, 6)
    print('Both primitive roots. Restriction ranks 9, 10, 10, 10 and six relations checked')


if __name__ == '__main__':
    generic()
    collisions()
    edges()
    isolated()
