"""Verify representative AS windows and differential ranks in the incidence table."""
from contextlib import redirect_stdout
from itertools import combinations, permutations, product
from math import prod

import sympy as sp

from component_charts import X, edge_chart, edge_ranks, row_rank
from finite_rank_recognition import recognize
from incidence_charts import a, polynomial, remaining, transverse, triple_data, window
from verify_higher_incidence import components, incidence


def central_rank(r):
    """Evaluate the ternary relations on the left after killing t."""
    coords = sp.Matrix(X[1:])
    forms = [r[:, i].reshape(4, 4)[1:, 1:] for i in range(3, 6)]
    evaluation = sp.Matrix.hstack(*(m.T*coords for m in forms))
    pairs = list(combinations(range(3), 2))
    minors = [evaluation.extract(u, v).det() for u, v in product(pairs, repeat=2)]
    return row_rank([tuple(sp.hessian(q, coords)) for q in minors])


def verify_family(family, dimension):
    r = family.relations.subs(family.base)
    assert not r.free_symbols
    if family.name in {'QP', 'QPS', 'LQP', 'LQPS', 'PS', 'Z', 'LQNPE', 'LQPE',
                       'LQPSE', 'U2', 'LQNPSE', 'low', 'PB', 'PW'}:
        assert central_rank(r) == 6
    w = window(r)
    assert recognize(w, as_only=True) is True, family.name
    reduced = transverse(family)
    orbit, rank = edge_ranks(reduced)
    assert rank+30 == dimension and rank-orbit == len(reduced.base)
    assert reduced.relations.subs(reduced.base) == r
    params, matrix = edge_chart(reduced)
    assert len(set(params)) == len(params) == rank
    assert set(params) == matrix.free_symbols
    point = dict.fromkeys(params, 0)
    point.update(reduced.base)
    assert matrix.subs(point).row_join(r).rank() == 6
    print(family.name, orbit, rank, rank+30, *reduced.base, flush=True)


def check_two_marks():
    """Substitute the rational basis directly in the two-mark relations at q=i."""
    from component_charts import word

    i = sp.I
    x = (sp.eye(4)[:, 2]-i*sp.eye(4)[:, 3])/2
    y = (sp.eye(4)[:, 2]+i*sp.eye(4)[:, 3])/2
    u = sp.eye(4)[:, 1]
    xx, yy = sp.eye(4)[:, 2], sp.eye(4)[:, 3]
    tens = sp.kronecker_product
    first, second = tens(x, u)-i*tens(u, x), tens(y, u)+i*tens(u, y)
    assert (first+second).expand() == word(2, 1)-word(1, 3)
    assert (i*(first-second)).expand() == word(3, 1)+word(1, 2)
    last = tens(y, x)-i*tens(x, y)
    assert (4*last/(1-i)).applyfunc(sp.cancel) == (
        tens(xx, xx)+tens(yy, yy)+word(2, 3)-word(3, 2))


def check_hesse():
    """Tetrahedral contraction allowing unequal coefficients of the three cubes."""
    d, r = sp.symbols('d r')

    def term(indices):
        if len(set(indices)) == 1:
            return r if indices[0] == 0 else 1
        return d/2 if len(set(indices)) == 3 else 0

    total = 0
    for p in product(tuple(permutations(range(3))), repeat=4):
        sign = prod(sp.LeviCivita(*v) for v in p)
        total += sign*prod(term([p[j][i-(i > j)] for j in range(4) if j != i])
                           for i in range(4))
    invariant = sp.expand(2*total/3)
    assert invariant == d**4-8*d*r
    assert sp.cancel(invariant.subs({d: 2*a, r: (a**4-1)/a})) == 16


def check_triple():
    """Full rational cyclic tensor, before specializing the conic parameter."""
    from indexed_comparison import rotate
    from verify_triple_closed import WORDS, aligned, a as first, b as second

    k, r, h = triple_data()
    assert sp.cancel(r*r+1-2*h*h) == 0
    w = sp.zeros(16)
    factors = (1, sp.I, h, sp.I*h)
    for x, y, z, u in WORDS:
        entry = aligned(x, y, z, u).subs({first: r, second: sp.I})
        w[4*x+(y ^ 2), 4*z+(u ^ 2)] = sp.cancel(factors[y]*factors[u]*entry)
    assert sum(bool(v) for v in w) == 64
    assert all(sp.cancel(v).as_numer_denom()[0].is_polynomial(k) and not v.has(sp.I)
               for v in w)
    assert tuple(w) == rotate(tuple(w), 1)
    family = next(h for h in remaining() if h.name == 'BCW')
    assert (r.subs(family.base), h.subs(family.base)) == (7, 5)
    coeffs = family.relations*sp.diag(h, h, 1, 1, 1, 1)
    assert (coeffs-w[:, [0, 1, 2, 3, 6, 7]]).applyfunc(sp.cancel).is_zero_matrix
    sample = window(family.relations.subs(family.base))
    assert sample.reshape(256, 1).row_join(w.subs(family.base).reshape(256, 1)).rank() == 1


def field_counts(tags):
    """Field-rational geometric labels. A nonfixed conjugate pair contributes zero."""
    period = {k: components[k][2] if k in components else 2 if k in ('BW', 'CW') else 1
              for k in tags}
    for i, j in product((0, 1), repeat=2):
        hidden = (set() if i else set('bc')) | (set() if j else set('de'))
        visible = {k for k, v in tags.items() if hidden.isdisjoint(v)}
        pairs = {(k, p) for k in visible for p in (1, 2, 4) if period[k] % p == 0}
        sizes = [len({tags[k] for k in visible}), len({(tags[k], p) for k, p in pairs}),
                 len(visible), len(pairs)]
        assert sizes == [n+2*(i+j) for n in (49, 57, 60, 68)]
        print('Square roots', i, j, *sizes)


def verify():
    with redirect_stdout(None):
        _, tags, dimensions, _, _ = incidence()
    target = {k for k, v in tags.items() if len(v) > 1 and set(v) <= set('LQNPSE')}
    assert len(target) == 32 and len({tags[k] for k in target}) == 21
    for family in polynomial():
        target.remove(family.name)
        verify_family(family, dimensions[family.name])
    assert not target
    print('32 pieces over 21 supports verified')
    check_two_marks()
    check_hesse()
    check_triple()
    other = {k for k, v in tags.items()
             if len(v) > 1 and set(v).intersection('BCW') and v not in ('BW', 'CW')}
    assert len(other) == 11
    for family in remaining():
        other.remove(family.name)
        verify_family(family, dimensions[family.name])
    assert not other
    print('11 further pieces verified')
    field_counts(tags)


if __name__ == '__main__':
    verify()
