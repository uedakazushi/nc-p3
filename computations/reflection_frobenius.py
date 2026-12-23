"""Pointed reflection windows from two commutative Frobenius algebras of length four.

All computations use rational coefficients. A marked Gram matrix is assumed
already in its two opposite symmetric frames. Neither the chart nor the mark
alone implies AS regularity. See sections/marked_reflection_triples.tex.
"""
import argparse
from dataclasses import dataclass
from itertools import combinations, product
import json
from pathlib import Path

from flint import nmod_mat
import sympy as sp

from component_charts import tangent_and_orbit
from finite_rank_recognition import (finite_edge_by_minors, maximal_minors, minor_cokernel,
                                     overlap_dimension, recognize, reflection_ranks, sparse)
from indexed_comparison import ASWindow, primitive

CYCLIC = ((1, 2), (2, 0), (0, 1))
IDS = (1, 2, 3, 4, 8, 12)
SAMPLE = (1, 1, 1, 2, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1)
PRIME = 65521


def commutators(form, operators):
    """Both indices of D have the cyclic order 23,31,12."""
    cols = []
    for i, j in CYCLIC:
        a, b = operators[i], operators[j]
        c = form*(a*b-b*a)
        cols.append(sp.Matrix([c[m, n] for m, n in CYCLIC]))
    return sp.Matrix.hstack(*cols)


def traceless(x):
    return x-sp.eye(3)*x.trace()/3


def linear_combination(operators, v):
    return sum((a*x for a, x in zip(operators, v, strict=True)), sp.zeros(operators[0].rows))


def compose(operators, t):
    return [linear_combination(operators, t[:, j]) for j in range(3)]


@dataclass
class Frobenius:
    """Metric and projected multiplications on the orthogonal complement of 1."""
    form: sp.Matrix
    operators: list

    def matrices(self):
        """Left multiplications in the basis 1,e1,e2,e3."""
        return [sp.eye(4)]+[sp.Matrix.vstack(
            sp.Matrix([[0]]).row_join(self.form[i, :]),
            sp.eye(3)[:, i].row_join(r)) for i, r in enumerate(self.operators)]

    def validate(self):
        p = self.form
        if p.shape != (3, 3) or p != p.T or not p.det() or len(self.operators) != 3:
            raise ValueError('Expected a nonsingular symmetric form and three operators')
        if any(p*r != r.T*p for r in self.operators):
            raise ValueError('The multiplications must be self-adjoint')
        if any(a*b != b*a for a, b in combinations(self.matrices(), 2)):
            raise ValueError('The full multiplications must commute')
        return self

    def weight_frame(self):
        """Canonical basis and three elementary symmetric functions at distinct weights."""
        matrices = self.matrices()
        omega = sp.diag(1, self.form).inv()*sp.Matrix([a.trace() for a in matrices])
        z = linear_combination(matrices, omega)
        if not z.det():
            raise ValueError('The algebra is not etale')
        xi = z.inv()
        h = sp.Matrix.hstack(*[(xi**i)[1:, 0] for i in range(1, 4)])
        if not h.det():
            raise ValueError('The weights are not distinct')
        _, minus_one, a, b, c = xi.charpoly().all_coeffs()
        assert minus_one == -1
        return (a, -b, c), h


def recover_algebra(p, operators):
    """Lift a plane using arbitrary coordinates. No square root is selected."""
    a = [traceless(z) for z in operators]
    d = commutators(p, a)
    if not d.det():
        raise ValueError('The commutator matrix is singular')
    l = -d.inv()*p.cofactor_matrix()
    n = l.inv().T
    alpha = 1/l.det()
    b = compose(a, n)
    r = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        r.append(b[i]+(b[j][j, i]-b[i][j, j])*sp.eye(3))
    f = Frobenius(alpha*p, r).validate()
    return f, n.inv(), alpha


def weight_algebra(e2, e3, e4):
    """Use the companion matrix of t^4 - t^3 + e2*t^2 - e3*t + e4."""
    z = sp.Matrix([[0, 0, 0, -e4], [1, 0, 0, e3], [0, 1, 0, -e2], [0, 0, 1, 1]])
    moments = [(z**i).trace() for i in range(8)]
    p = sp.Matrix(4, 4, lambda i, j: moments[i+j+1])
    if not p.det():
        raise ValueError('The four weights must be distinct and nonzero')
    h = sp.eye(4)
    for i in range(1, 4):
        h[0, i] = -moments[i+1]
    ops = [(h.inv()*(z**i-moments[i+1]*sp.eye(4))*h)[1:, 1:] for i in range(1, 4)]
    return Frobenius((h.T*p*h)[1:, 1:], ops).validate()


def local_product(types, weights):
    """Product of k[t]/t^n, or the type 'xy' for k[x,y]/(x^2,y^2)."""
    sizes = [4 if n == 'xy' else n for n in types]
    weights = list(map(sp.Rational, weights))
    if (not all(n in (1, 2, 3, 4) for n in sizes) or sum(sizes) != 4
            or len(weights) != len(types) or sum(weights) != 1):
        raise ValueError('The lengths must sum to four and the weights to one')
    unit = sp.zeros(4, 1)
    mu = sp.zeros(1, 4)
    mult = []
    start = 0
    for n, length, a in zip(types, sizes, weights, strict=True):
        if length == 1 and not a:
            raise ValueError('A simple factor must have nonzero weight')
        unit[start] = 1
        mu[start+length-1] = 1
        mu[start] = a
        for i in range(length):
            z = sp.zeros(4)
            for j in range(length):
                if n == 'xy':
                    if not i & j:
                        z[start+(i | j), start+j] = 1
                elif i+j < length:
                    z[start+i+j, start+j] = 1
            mult.append(z)
        start += length
    h = sp.Matrix.hstack(unit, *mu.nullspace())
    z = h.inv()
    matrices = [z*linear_combination(mult, h[:, i])*h for i in range(1, 4)]
    form = sp.Matrix.vstack(*[m[0, 1:] for m in matrices])
    return Frobenius(form, [m[1:, 1:] for m in matrices]).validate()


@dataclass
class Triple:
    u: Frobenius
    v: Frobenius
    t: sp.Matrix

    def dagger(self):
        return self.v.form.inv()*self.t.T*self.u.form

    def shift(self):
        return Triple(self.v, self.u, self.dagger())

    def edge(self):
        """Six columns in complementary coordinates. Rows IDS form the identity."""
        if self.t.shape != (3, 3) or not self.t.det():
            raise ValueError('The connecting map must be invertible')
        a = [traceless(x) for x in compose(self.u.operators, self.t)]
        b = [traceless(x) for x in compose(self.v.operators, self.dagger())]
        r = sp.zeros(16, 6)
        for i in range(3):
            r[i+1, i] = r[4*(i+1), i+3] = 1
        for i, j in product(range(3), repeat=2):
            r[4*(i+1)+j+1, :] = a[i][:, j].col_join(b[j][:, i]).T
        return r

    def tensor(self):
        r = self.edge()
        return r*sp.diag(self.u.form, -self.v.form)*r.T

    def parameters(self):
        x, a = self.u.weight_frame()
        y, b = self.v.weight_frame()
        m = a.inv()*self.t*b
        if not m[0, 0]:
            raise ValueError('The selected projective chart misses this map')
        return (*x, *y, *tuple(m/m[0, 0])[1:])


def chart(parameters):
    if len(parameters) != 14:
        raise ValueError('Expected fourteen rational parameters')
    v = tuple(map(sp.Rational, parameters))
    t = sp.Matrix(3, 3, (1, *v[6:]))
    if not t.det():
        raise ValueError('The connecting matrix is singular')
    return Triple(weight_algebra(*v[:3]), weight_algebra(*v[3:6]), t)


def marked_triple(w):
    """Return triple, changes of frames and multiplier for the mark at the two origins.

    If the mark is at arbitrary points, first choose frames with the points
    as their first columns and pull the two-form Gram matrix back to them.
    """
    if (w.shape != (16, 16) or any(w[0, :]) or w != w.T or
            any(w[4*i+j, 4*k+l] != w[4*i+l, 4*k+j]
                for i, j, k, l in product(range(4), repeat=4))):
        raise ValueError('Expected an opposite-symmetric matrix with the indicated mark')
    gram = w.extract(IDS, IDS)
    if not gram.det():
        raise ValueError('The marked point is not simple')
    r = w[:, IDS]*gram.inv()
    if r*gram*r.T != w:
        raise ValueError('Expected a Gram matrix of rank six')
    a = [sp.Matrix.hstack(*[r[4*(i+1)+j+1, :3].T for j in range(3)]) for i in range(3)]
    b = [sp.Matrix.hstack(*[r[4*(i+1)+j+1, 3:].T for i in range(3)]) for j in range(3)]
    u, t, alpha = recover_algebra(gram[:3, :3], a)
    v, s, beta = recover_algebra(gram[3:, 3:], b)
    result = Triple(u, v, t)
    ratio = s*result.dagger().inv()
    d = ratio[0, 0]
    assert ratio == d*sp.eye(3) and d**2 == -beta/alpha
    g, h = sp.eye(4), sp.eye(4)
    g[0, 1:] = sp.Matrix([[z.trace()/3 for z in a]])
    h[0, 1:] = sp.Matrix([[z.trace()/3 for z in b]])
    h[0, :] /= d
    return result, g, h, alpha


def failed_socles(d, e, f):
    """Count geometric one-dimensional ideals ks with rank m_(F s) less than three.

    f is the map from the first unit complement to the second. The routine
    works with arbitrary rational forms, including nonsplit and nonreduced
    algebras. All rank and gcd tests are in characteristic zero.
    """
    matrices = d.matrices()
    gram = sp.Matrix(4, 4, lambda i, j: (matrices[i]*matrices[j]).trace())
    radical = gram.nullspace()
    if radical:
        stacked = sp.Matrix.vstack(*[linear_combination(matrices, x) for x in radical])
        socle = sp.Matrix.hstack(*stacked.nullspace())
    else:
        socle = sp.eye(4)
    r = socle.cols
    assert r == gram.rank()
    pivots = list(socle.T.rref()[1])
    back = socle[pivots, :].inv()
    z = sp.Symbol('z')
    for h in range(r*(r-1)+1):
        m = matrices[1]+h*matrices[2]+h*h*matrices[3]
        c = back*(m*socle)[pivots, :]
        assert m*socle == socle*c
        chi = sp.Poly(c.charpoly(z).as_expr(), z, domain=sp.QQ)
        if chi.is_sqf:
            break
    else:
        raise ArithmeticError('Could not separate the socle lines')
    directions = f*socle[1:, :]*(z*sp.eye(r)-c).adjugate()
    op = e.matrices()[1:]
    for j in range(r):
        a = linear_combination(op, directions[:, j])
        if not any(a):
            continue
        for minor in a.adjugate():
            chi = chi.gcd(sp.Poly(minor, z, domain=sp.QQ))
            if chi.degree() == 0:
                return 0
    return chi.degree()


def recognize_triple(triple):
    """All-degree test. Report memberships only when all edges are finite."""
    triple.u.validate()
    triple.v.validate()
    if triple.t.shape != (3, 3) or not triple.t.det():
        raise ValueError('The connecting matrix must be invertible')
    bad = [failed_socles(triple.u, triple.v, triple.t.inv()),
           failed_socles(triple.v, triple.u, triple.dagger().inv())]
    if any(bad):
        return dict(regular=False, failed_socles=bad, finite=False)
    r = triple.edge()
    if not finite_edge_by_minors([sparse(r[:, i]) for i in range(6)]):
        return dict(regular=True, failed_socles=bad, finite=False)
    ranks = reflection_ranks(r)
    if ranks not in ((0, 0), (8, 8), (6, 8), (8, 6), (6, 6)):
        raise ArithmeticError('Unexpected axis ranks for a finite marked triple')
    components = [] if 6 in ranks else ['B', 'W'] if ranks == (8, 8) else ['B']
    return dict(regular=bool(components), failed_socles=bad, finite=True,
                axis_ranks=list(ranks), components=components)


def load_marked(path):
    """Input in opposite-symmetric frames with the chosen mark at (e0,e0)."""
    data = json.loads(path.read_text())
    if (not isinstance(data, list) or len(data) != 256 or
            not all(type(x) in (int, str) for x in data)):
        raise ValueError('Expected 256 integers or rational strings')
    return marked_triple(sp.Matrix(16, 16, list(map(sp.Rational, data))))[0]


def _residue(c, modulus):
    return int(c.p)*pow(int(c.q), -1, modulus) % modulus


def _edge_mod(parameters):
    p = PRIME
    triple = chart(parameters)
    # The formulas through the two companions are integral at p if these
    # determinants are units. All inputs here are integers and p is odd, >3.
    for m in (triple.u.form, triple.v.form, triple.t):
        assert _residue(m.det(), p)
    return nmod_mat(16, 6, [_residue(x, p*p) for x in triple.edge()], p*p)


def differential_ranks():
    """Lower bounds over QQ by the first-order calculation mod p^2."""
    p = PRIME
    assert sp.isprime(p)
    r = _edge_mod(SAMPLE)
    rows = []
    h = sp.eye(16)-sp.Matrix(r.tolist())*sp.eye(16)[list(IDS), :]
    h = nmod_mat(16, 16, [int(x) % (p*p) for x in h], p*p)
    assert not any((h*r).entries())
    for i, j in product(range(4), repeat=2):
        a = sp.zeros(4)
        a[i, j] = 1
        for factors in ((a, sp.eye(4)), (sp.eye(4), a)):
            op = nmod_mat(16, 16, [int(x) for x in sp.kronecker_product(*factors)], p*p)
            rows.append([int(x) % p for x in (h*op*r).entries()])
    orbit = nmod_mat(rows, p).rank()
    for j in range(14):
        pars = list(SAMPLE)
        pars[j] += p
        vals = (h*_edge_mod(pars)).entries()
        assert all(not int(x) % p for x in vals)
        rows.append([int(x)//p for x in vals])
    return orbit, nmod_mat(rows, p).rank()


def verify():
    m = chart(SAMPLE)
    w = m.tensor()
    assert m.parameters() == SAMPLE
    recovered, g, h, scale = marked_triple(w)
    assert recovered.parameters() == SAMPLE
    pair = sp.kronecker_product(g, h)
    assert pair.T*recovered.tensor()*pair == scale*w
    rel = [sparse(x) for x in w.columnspace()]
    opposite = [sparse(x.reshape(4, 4).T.reshape(16, 1)) for x in w.columnspace()]
    for e in (rel, opposite):
        minors = maximal_minors(e)
        assert [minor_cokernel(minors, n) for n in (4, 6)] == [20, 20]
    assert overlap_dimension([rel, opposite]*2, 0) == 4
    assert reflection_ranks(w) == (0, 0)
    assert (m.u.form.det(), m.v.form.det(), m.t.det()) == (125, 12, 2)
    window = ASWindow(w)
    assert window.quartic % PRIME == 50431
    assert [_residue(window.signature(i)[1], PRIME) for i in (0, 1)] == [35799, 1824]
    assert recognize(w) == ['B']
    assert window.minimum_period() == 2 and window.trace_tables() is not None
    ranks = (*tangent_and_orbit(w), *differential_ranks())
    assert ranks == (74, 60, 30, 44)
    print('B', *ranks, 'period', window.minimum_period())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--sample', action='store_true', help='export the rational witness')
    mode.add_argument('--parameters', nargs=14, help='construct a tensor from 14 rational inputs')
    mode.add_argument('--window', type=Path,
                      help='test a symmetric marked tensor at (e0, e0) in JSON format')
    parser.add_argument('--check', action='store_true', help='test the parameters for AS regularity')
    args = parser.parse_args()
    if args.sample or args.parameters or args.window or args.check:
        try:
            triple = load_marked(args.window) if args.window else chart(args.parameters or SAMPLE)
            if args.window or args.check:
                print(json.dumps(recognize_triple(triple)))
            else:
                print(json.dumps(primitive(triple.tensor())))
        except (OSError, TypeError, ValueError, ZeroDivisionError) as exc:
            parser.error(str(exc))
    else:
        verify()


if __name__ == '__main__':
    main()
