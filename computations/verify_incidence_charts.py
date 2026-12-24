"""Verify representative AS windows and differential ranks in the incidence table."""
from contextlib import redirect_stdout
from itertools import combinations, product

import sympy as sp

from component_charts import X, edge_chart, edge_ranks, row_rank
from finite_rank_recognition import recognize
from incidence_charts import polynomial, transverse, window
from verify_higher_incidence import incidence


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
                       'LQPSE', 'U2', 'LQNPSE', 'low'}:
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


if __name__ == '__main__':
    verify()
