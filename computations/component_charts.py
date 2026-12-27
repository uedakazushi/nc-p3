"""Explicit smooth points and independent parameters on components of the window scheme.

The six signed cyclic charts use rational functions in the generic parameters.
Sample keys L, Q, N, P, S, E correspond to Tet, QC, Sk, CP, P_7, Exc respectively.
The conormal, orbit and edge ranks are computed over QQ, separately from the
polynomial identities. See sections/local_component_test.tex.
"""
import argparse
from dataclasses import dataclass
from itertools import combinations, combinations_with_replacement, product
import json

from flint import fmpz_mat
import sympy as sp

from finite_rank_recognition import evaluation_cubics, maximal_minors, minor_cokernel, recognize, sparse
from indexed_comparison import orbit_dimension, primitive, rotate


I = range(4)
CYCLES = ((1, 2, 3), (2, 3, 1), (3, 1, 2))
X = sp.symbols('x0:4')


def word(i, j):
    col = sp.zeros(16, 1)
    col[4*i+j] = 1
    return col


def bracket(i, j, q=1):
    return word(i, j)-q*word(j, i)


def sym(poly):
    """Symmetric lift of a homogeneous quadratic in X."""
    return sp.hessian(poly, X).reshape(16, 1)/2


def exchange(coeffs, pairs=((0, 5), (1, 4), (2, 3))):
    b = sp.zeros(6)
    for (i, j), c in zip(pairs, coeffs, strict=True):
        b[i, j] = b[j, i] = c
    return b


@dataclass
class Chart:
    name: str
    base: dict
    relations: sp.Matrix
    pairing: sp.Matrix

    def tensor(self):
        return self.relations*self.pairing*self.relations.T

    def point(self):
        return self.tensor().subs(self.base)


def six_charts():
    """Each chart has exactly the indicated number of transverse parameters."""
    a, b, c = sp.symbols('a b c')
    qs = (a, b, 1/(a*b), c, a/c, b*c)
    rel = [bracket(i, j, q) for (i, j), q in zip(combinations(I, 2), qs, strict=True)]
    yield Chart('L', {a: 2, b: 3, c: 5}, sp.Matrix.hstack(*rel), exchange((1, -c, a*b)))

    z, x, y, t = X
    rel = [bracket(0, 1), bracket(0, 2, a), bracket(0, 3, 1/a),
           bracket(1, 2, b), bracket(1, 3, 1/b),
           bracket(2, 3, a*b)-sym(z*z+c*z*x+x*x)]
    yield Chart('Q', {a: 2, b: 3, c: 1}, sp.Matrix.hstack(*rel), exchange((1, -b, a)))

    rel = []
    for (i, j, k), u in zip(CYCLES, (a, b, -(a+b)/(1+a*b)), strict=True):
        rel.extend([bracket(0, i)-u*bracket(j, k, -1),
                    bracket(j, k)-bracket(0, i, -1)])
    pairing = exchange((1+b, 1-a, 1+a*b), ((0, 1), (2, 3), (4, 5)))
    yield Chart('N', {a: 2, b: 3}, sp.Matrix.hstack(*rel), pairing)

    pairing = exchange((1, 1, 1), ((0, 3), (1, 4), (2, 5)))
    h = sp.symbols('h0:7')
    cubics = (z*z*x, z*z*y, z*z*t, z*x*x, z*x*y, x**3, x*y*t)
    f = 4*x*y*t+x**3+y**3+t**3+z*(x+y+t)**2/2
    f += sum(u*v for u, v in zip(h, cubics, strict=True))
    rel = [bracket(0, i) for i in range(1, 4)]
    rel += [bracket(j, k)+sym(f.diff(X[i])) for i, j, k in CYCLES]
    yield Chart('P', dict.fromkeys(h, 0), sp.Matrix.hstack(*rel), pairing)

    h = sp.symbols('h0:6')
    field = [x**2+x*y-4*x*t+2*y*t, y**2+2*y*t-6*y*x+3*t*x, t**2+4*t*x-3*t*y+5*x*y]
    field[0] += h[0]*y*y+h[1]*y*t+h[2]*t*t-h[4]*x*x/2
    field[1] += h[3]*x*x+h[4]*x*y+h[5]*x*t
    assert sp.expand(sum(u.diff(v) for u, v in zip(field, X[1:], strict=True))) == 0
    rel = [bracket(j, k) for i, j, k in CYCLES]
    rel += [bracket(0, i)-sym(field[i-1]) for i in range(1, 4)]
    yield Chart('S', dict.fromkeys(h, 0), sp.Matrix.hstack(*rel), pairing)

    # Exceptional three-edge normal form in the same ordered variables.
    d = (-5*z, -x, 3*y, 7*t)
    n = (0, z, x, y)
    correction = {(0, 3): 125*z*z/12, (1, 3): 125*z*x/12,
                  (2, 3): -625*z*z/16+135*z*y/4-35*x*x/3}
    rel = [bracket(i, j)-sym(d[i]*n[j]-d[j]*n[i]+correction.get((i, j), 0))
           for i, j in combinations(I, 2)]
    pairing = exchange((12, -12, 12))
    pairing[0, 0], pairing[1, 1] = 250, -90
    pairing[0, 2] = pairing[2, 0] = 105
    pairing[0, 3] = pairing[3, 0] = -15
    yield Chart('E', {}, sp.Matrix.hstack(*rel), pairing)


def check_central(chart):
    """Enlarge P to all cubics, then test its ternary relations at the witness."""
    # Pairing only couples fixed to varying columns, so the correction is linear.
    for monomial in combinations_with_replacement(X, 3):
        f = sp.prod(monomial)
        cols = [bracket(0, i) for i in range(1, 4)]
        cols += [bracket(j, k)+sym(f.diff(X[i])) for i, j, k in CYCLES]
        r = sp.Matrix.hstack(*cols)
        tensor = r*chart.pairing*r.T
        assert tuple(-tensor) == rotate(tuple(tensor), 1)

    variables = sp.symbols('p:3')
    r = chart.relations.subs(chart.base)
    m = (r[:, 3:]*sp.Matrix(variables)).reshape(4, 4)[1:, 1:]
    pairs = list(combinations(range(3), 2))
    minors = [m.extract(a, b).det() for a, b in product(pairs, repeat=2)]
    coefficients = [tuple(sp.hessian(q, variables)) for q in minors]
    assert row_rank(coefficients) == 6


def row_rank(rows):
    """Clear rational denominators row by row. Allow zero vectors."""
    integral = [list(primitive(row)) for row in rows if any(row)]
    return fmpz_mat(integral).rank() if integral else 0


def tangent_and_orbit(w):
    """Projective tangent dimension for the two rank cuts, and orbit dimension."""
    values = primitive(w)
    conormal = []
    for i in (0, 1):
        matrix = sp.Matrix(16, 16, rotate(values, i))
        left, right = matrix.T.nullspace(), matrix.nullspace()
        if len(left) != 10 or len(right) != 10:
            raise ValueError('Expected both adjacent ranks to be six')
        for a, b in product(left, right):
            conormal.append(rotate(tuple(a*b.T), -i))
    return 255-row_rank(conormal), orbit_dimension(values)


def frame_columns(chart):
    """Projected two-frame derivatives in a fixed order on the first edge."""
    r = chart.relations.subs(chart.base)
    if r.rank() != 6:
        raise ValueError('Expected six independent relations')
    dual = sp.Matrix.hstack(*r.T.nullspace()).T
    cols = []
    for a, b in product(I, repeat=2):
        g = word(a, b).reshape(4, 4)
        for x, y in ((g, sp.eye(4)), (sp.eye(4), g)):
            cols.append((dual*sp.kronecker_product(x, y)*r).reshape(60, 1))
    return dual, sp.Matrix.hstack(*cols)


def edge_ranks(chart):
    """Two-frame tangent rank and rank after adjoining all chart derivatives."""
    dual, frames = frame_columns(chart)
    rows = [tuple(frames[:, j]) for j in range(32)]
    orbit = row_rank(rows)
    for x in chart.base:
        rows.append(tuple(dual*chart.relations.diff(x).subs(chart.base)))
    return orbit, row_rank(rows)


def polynomial_relations(chart):
    """Clear denominators in each column for the projective parametrization."""
    cols = []
    degree = 0
    for j in range(6):
        col = chart.relations[:, j]
        if not chart.base:
            cols.append(col)
            continue
        den = sp.lcm([sp.denom(sp.cancel(x)) for x in col])
        vals = [sp.cancel(x*den) for x in col]
        degree += max(sp.Poly(x, *chart.base).total_degree() for x in vals if x)
        cols.append(sp.Matrix(vals))
    return sp.Matrix.hstack(*cols), degree


def edge_chart(chart):
    """Generically finite chart matrix. Use its 6-row minors in Plücker space.

    The first output is the ordered parameter list. The second is a 16 by 6
    polynomial matrix, not a test by substitution for points on the boundary.
    """
    _, frames = frame_columns(chart)
    pivots = frames.rref()[1]
    u = sp.symbols(f'u0:{len(pivots)}')
    g = [sp.eye(4), sp.eye(4)]
    for v, j in zip(u, pivots, strict=True):
        g[j % 2][j//8, j//2 % 4] += v
    matrix, _ = polynomial_relations(chart)
    return (*chart.base, *u), sp.kronecker_product(*g)*matrix


def check_chart(chart):
    # Check an identity over the function field before specializing any parameter.
    generic = chart.tensor()
    assert all(sp.cancel(x+y) == 0 for x, y in zip(generic, rotate(tuple(generic), 1)))
    if chart.name == 'P':
        check_central(chart)
    w = generic.subs(chart.base)
    assert chart.pairing.subs(chart.base).det() != 0
    assert recognize(w, as_only=True) is True
    t, r = tangent_and_orbit(w)
    s, d = edge_ranks(chart)
    assert d-s == len(chart.base)
    assert r+d-s == t and r-s == 30
    rel = [sparse(x) for x in chart.relations.subs(chart.base).columnspace()]
    assert evaluation_cubics(rel).rank() == 20
    c6 = minor_cokernel(maximal_minors(rel), 6)
    params, edge = edge_chart(chart)
    assert len(params) == d
    base = {v: chart.base.get(v, 0) for v in params}
    sample = edge.xreplace(base)
    assert sample.rank() == 6 and sample.row_join(chart.relations.subs(chart.base)).rank() == 6
    dual = sp.Matrix.hstack(*sample.T.nullspace()).T
    assert row_rank(tuple(dual*edge.diff(v).xreplace(base)) for v in params) == d
    return t, r, s, d, c6, 12+polynomial_relations(chart)[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', choices=tuple('LQNPSE'),
                        help='print one primitive rational witness in tensor JSON format')
    args = parser.parse_args()
    if args.sample:
        chart = next(v for v in six_charts() if v.name == args.sample)
        print(json.dumps(primitive(chart.point())))
        return
    expected = {'L': (60, 57, 27, 30, 34, 20), 'Q': (62, 59, 29, 32, 31, 18),
                'N': (62, 60, 30, 32, 28, 16), 'P': (67, 60, 30, 37, 26, 15),
                'S': (63, 57, 27, 33, 38, 14), 'E': (59, 59, 29, 29, 34, 12)}
    for chart in six_charts():
        result = check_chart(chart)
        print(chart.name, *result, flush=True)
        assert result == expected.pop(chart.name)
    assert not expected


if __name__ == '__main__':
    main()
