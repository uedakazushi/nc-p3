"""Balanced four-dimensional Sklyanin chart, monomial symmetry and its six boundary lines."""
from itertools import product
from sympy import I, Matrix, Symbol, eye, kronecker_product, simplify, symbols, zeros

ORDER = range(4)
CYCLES = ((1, 2, 3), (2, 3, 1), (3, 1, 2))
S = symbols('s1:4')
T = symbols('t1:4')


def word(a, b):
    result = zeros(16, 1)
    result[4*a + b] = 1
    return result


def cm(a, b):
    return word(a, b) - word(b, a)


def ac(a, b):
    return word(a, b) + word(b, a)


def relations(s, t):
    rows = []
    for (i, j, k), si, ti in zip(CYCLES, s, t, strict=True):
        rows.append(si*cm(0, i) - ti*ac(j, k))
        rows.append(si*cm(j, k) - ti*ac(0, i))
    return rows


def monomial_matrix(perm, coeff):
    m = zeros(4)
    for j in ORDER:
        m[perm[j], j] = coeff[j]
    return m


def check_symmetry():
    phase = (1, I, I, -1)
    tau = monomial_matrix((1, 0, 3, 2), phase)
    cycle = monomial_matrix((0, 2, 3, 1), (1,)*4)
    involutions = [cycle**j * tau * cycle**(-j) for j in range(3)]
    signs = [Matrix.diag(*v) for v in product((1,-1), repeat=4) if v[0]*v[1]*v[2]*v[3] == 1]
    assert all(any(g[i,i] != g[j,j] for g in signs) for i in ORDER for j in range(i))
    assert {j for g in [eye(4), *involutions] for j in ORDER if g[j, 0] != 0} == set(ORDER)
    original = relations(S, T)
    for g in [*signs, *involutions]:
        square = kronecker_product(g, g)
        for j, r in enumerate(original):
            transformed = square*r
            pair = original[2*(j//2):2*(j//2)+2]
            assert any(transformed == u*s for u in (1, -1, I, -I) for s in pair)
    # The pure commutator and anticommutator in each of the six columns are
    # independent from all ten others. Every combination at every infinity has rank six.
    blocks = relations((1,)*3, (0,)*3) + relations((0,)*3, (1,)*3)
    assert Matrix.hstack(*blocks).rank() == 12
    ratios = Matrix([[1 if i==j else -1 for j in range(3)] for i in range(3)])
    assert abs(ratios.det()) == 4


def check_boundary():
    a = Symbol('a', nonzero=True)
    for sign in (1, -1):
        b = sign*I*a
        p = Matrix([[0, b/a], [1, 0]])
        q = Matrix([[0, b], [a, 0]])
        twist = kronecker_product(p, q)
        assert simplify(twist**2 + a*a*eye(4)) == zeros(4)
        # Put the two commuting letters before the other two in every mixed bracket.
        r = relations((1,)*3, (0, a, b))
        cross = (r[2], r[4], r[5], -r[3])
        pair = tuple(product((0, 1), (2, 3)))
        for j, (x, y) in enumerate(pair):
            expected = cm(x, y) - sum((twist[h, j] * ac(v, w) for h, (v, w) in enumerate(pair)), zeros(16, 1))
            assert (expected - cross[j]).applyfunc(simplify) == zeros(16, 1)
        assert r[:2] == [cm(0, 1), cm(2, 3)]


if __name__ == '__main__':
    check_symmetry()
    check_boundary()
    print('PASS: all homogeneous level-chart relations, irreducible monomial symmetry and singular boundary axes')
