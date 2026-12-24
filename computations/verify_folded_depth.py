"""Check the folded Hilbert identities and the central right-action certificate."""
from itertools import product
from math import comb

import sympy as sp

from finite_rank_recognition import (I, Paths, add, directions, direct_intersections,
                                     free_lift, sparse)
from verify_finite_rank_recognition import walsh_sample


def hilbert():
    z, n, u, v = sp.symbols('z n u v')
    cycle = sp.eye(4)[:, [3, 0, 1, 2]]
    assert cycle**4 == sp.eye(4)
    # Project the left complex to a starting vertex and the right one to an end.
    a = sp.symbols('a:4')
    for j in I:
        weights = [sp.Integer(0)]*4
        for h in range(5):
            weights[h % 4] += (-1)**h*comb(4, h)*z**h
        signed = sum((weights[i]*cycle**i for i in I), sp.zeros(4))
        assert (signed-(sp.eye(4)-z*cycle)**4).applyfunc(sp.expand).is_zero_matrix
        for degree in I:
            # All length-n terms start at j and end at j+n.
            start = (sp.diag(*a)*cycle**degree*signed)[j, :]
            end = (signed*sp.diag(*a)*cycle**degree)[:, j]
            assert sp.expand(sum(start)-a[j]*(1-z)**4) == 0
            assert sp.expand(sum(end)-a[(j-degree) % 4]*(1-z)**4) == 0
    p = lambda r: (n-r+1)*(n-r+2)*(n-r+3)/6
    assert sp.expand(p(u)-p(v)).coeff(n, 2) == (v-u)/2
    for degrees in [(4, 4, 4, 4), (4, 4, 4, 8), (4, 4, 8, 8)]:
        series = sp.Poly(sp.prod(sum(z**j for j in range(d)) for d in degrees), z)
        assert series.eval(1) == sp.prod(degrees)
        assert sp.expand(series.as_expr()*(1-z)**4-sp.prod(1-z**d for d in degrees)) == 0
        for stage in range(5):
            m = sp.prod(1-z**d for d in degrees[:stage])/(1-z)**4
            ratio = sp.cancel(sp.prod(1-z**d for d in degrees[stage:])*m)
            assert sp.expand(ratio-series.as_expr()) == 0
        print('Hilbert', degrees, series.eval(1), flush=True)


def sample():
    w = walsh_sample()
    edges = []
    for _ in I:
        cols = w.columnspace()
        assert len(cols) == 6
        edges.append([sparse(c) for c in cols])
        v = list(w)
        w = sp.Matrix(16, 16, [v[64*(j % 4)+j//4] for j in range(256)])
    assert direct_intersections(edges)
    paths = Paths(edges)
    assert all(paths.check(n, comb(n+3, 3)) for n in range(1, 6))
    centers = paths.center()
    assert centers is not None
    for direction in directions():
        equations = [[] for _ in I]
        for p, j in product(I, repeat=2):
            row = centers[j+1][p].copy()
            add(row, centers[0][p], -direction[j])
            equations[p].append(row)
        cut = Paths(edges, equations)
        if all(cut.check(n, sum(sum(w) == n for w in product(I, repeat=4)))
               for n in range(1, 14)):
            break
    else:
        raise AssertionError('No finite central cut of the expected shape')
    assert [sum(map(len, cut.bases[p])) for p in I] == [256]*4
    for p in I:
        assert free_lift(p, edges, equations, cut.bases)
    print('Walsh central action', direction, 4, 256, flush=True)
    # Confirm the first two successive multiplication maps in the same frames.
    for step in range(2):
        data = Paths(edges, [row[:step] for row in equations])
        limit = 6
        for n in range(1, limit+1):
            assert data.check(n, comb(n+3, 3)-step*(comb(n-1, 3) if n >= 4 else 0))
        for p, n in product(I, range(limit-3)):
            mat = sp.zeros(len(data.bases[p][n+4]), len(data.bases[p][n]))
            for j in range(mat.cols):
                for word, c in equations[(p+n) % 4][step].items():
                    for h, d in data.image(p, word, n, j).items():
                        mat[h, j] += sp.Rational(c*d)
            assert mat.rank() == mat.cols
    print('Two central multiplications, all four starting vertices verified')


if __name__ == '__main__':
    hilbert()
    sample()
