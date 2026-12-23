"""Check the geometric maps in the whole quotient over QQ without adjoining roots."""
import argparse
from itertools import combinations, permutations

from flint import fmpq, fmpq_mat, fmpq_poly
from sympy import Matrix, Rational, eye, kronecker_product

from edge_comparison import Edge, RATIONAL, _dimension, _inner
from edge_etale import finite_maps
from edge_field import ONE, ZERO
from verify_edge_spectrum import twist
from verify_finite_completion import examples, relations, single_site


def check_pair(r, s, record):
    def polynomial(row):
        return fmpq_poly([fmpq(x) for x in row])

    def matrix(x):
        return [[fmpq(str(t)) for t in row] for row in x.tolist()]

    n, f = record['count'], polynomial(record['polynomial'])
    assert n == f.degree() and n and f.gcd(f.derivative()) == 1
    g, h = ([polynomial(x) for x in record[k]] for k in ('left', 'right'))
    i4 = range(4)
    for m in (g, h):
        det = fmpq_poly()
        for p in permutations(i4):
            t = fmpq_poly([(-1)**sum(p[i] > p[j] for i, j in combinations(i4, 2))])
            for i in i4:
                t = (t*m[4*i+p[i]]) % f
            det += t
        assert f.gcd(det) == 1
    # Recover z as a ratio of linear forms on the first matrix. At each
    # root some denominator is nonzero, so proportional values force equality.
    z = fmpq_poly([0, 1])
    columns = [(x*z) % f for x in g]+g
    rows, rank = fmpq_mat([[x[k] for x in columns] for k in range(n)]).rref()
    pivots = [next(j for j in range(32) if rows[i, j]) for i in range(rank)]
    common = f
    for j in range(32):
        if j not in pivots:
            den = g[j] if j < 16 else fmpq_poly()
            for i, k in enumerate(pivots):
                if k < 16:
                    den -= rows[i, j]*g[k]
            common = common.gcd(den)
    assert common == 1
    perp = matrix(Matrix.hstack(*s.nullspace()).T)
    assert len(perp) == 10
    for row in matrix(r):
        image = [sum((x*g[4*i+k//4]*h[4*j+k%4] for k, x in enumerate(row) if x),
                     fmpq_poly()) % f for i in i4 for j in i4]
        assert all(not sum((x*v for x, v in zip(u, image)), fmpq_poly()) for u in perp)
    return sorted(t.degree() for t, k in f.factor()[1])


def direct(r, s):
    space = [[ONE if i == j else ZERO for i in range(16)] for j in range(16)]
    a, b = _inner(r), _inner(s)
    assert _dimension(a) == _dimension(b) == 30
    return finite_maps(a, b, RATIONAL, space, space)


def changed():
    r = single_site()
    l, m = eye(4), eye(4)
    l[1, 2], m[0, 1], m[3, 0] = 1, 2, -1
    row = eye(6)
    row[0, 2] = -3
    return r*kronecker_product(eye(4), l).T, row*r*kronecker_product(eye(4), m).T


def check(name, r, s, result, degrees):
    assert result.count == sum(degrees)
    assert check_pair(r, s, result.record()) == degrees
    print(name, result.count, degrees, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--large', action='store_true', help='also verify the two order-120 examples')
    args = parser.parse_args()
    assert __debug__
    for name, r, degrees in [('single site', single_site(), [1, 4]),
                             ('CI', next(examples())[1], [1, 1, 2, 2]),
                             ('ten double sites', relations(-4), [1, 4, 5, 5, 5])]:
        edge = Edge(r)
        assert edge.dimension == 30
        assert list(map(len, edge._spaces(edge))) == [16, 16]
        check(name, r, r, edge.projective_maps(edge), degrees)

    r, s = changed()
    check('changed frames', r, s, direct(r, s), [1, 4])
    r, s = twist(1, 1), twist(2, 3)
    a, b = Edge(r), Edge(s)
    f = finite_maps(a.inner, b.inner, RATIONAL, *a._spaces(b), symmetry=False)
    check('both scalar actions', r, s, f, [4])
    assert a.projective_maps(b).count == 4
    assert not direct(single_site(), relations(-4)).count
    print('Empty comparison', flush=True)

    if args.large:
        for value in (16, Rational(-16, 9)):
            r = relations(value)
            check('s='+str(value), r, r, direct(r, r), [1, 4, 5, 5, 5, 10, 10, 20, 20, 20, 20])


if __name__ == '__main__':
    main()
