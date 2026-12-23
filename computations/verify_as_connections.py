"""Independent distances from the 64 labels and two exact chart interpolations."""
from collections import Counter
from itertools import combinations, product

import sympy as sp

from as_connections import (SUPPORTS, TYPES, census, groups, interpolate,
                            network, shortest)
from elliptic_charts import _join, chart, field, slot
from split_inverse import _eye, _same, recover
from split_representatives import boundary_blocks, split_edge, split_window
from verify_higher_incidence import alphabet, components, incidence


def graph_checks():
    _, tags, _, _, _ = incidence()
    labels = set(tags.values())
    assert labels == set(SUPPORTS)
    periods = {s: ({1, 2, 4} if s == 'W' else
                   {1, 2} if s in ('B', 'C', 'h', 't', 'BW', 'CW') else {1})
               for s in labels}
    assert set(TYPES) == {(s, x) for s in labels for x in periods[s]}
    assert Counter(x for s, x in TYPES if 'W' in s) == {1: 7, 2: 3, 4: 1}
    inf = 100
    dist = {(i, j): (0 if i == j else
                     1 if any(i in w and j in w for w in labels) else inf)
            for i, j in product(alphabet, repeat=2)}
    for k, i, j in product(alphabet, repeat=3):
        dist[i, j] = min(dist[i, j], dist[i, k]+dist[k, j])
    parts = {frozenset(j for j in alphabet if dist[i, j] < inf) for i in alphabet}
    assert parts == {frozenset(w) for w in groups()}
    assert sorted(map(len, parts)) == [1]*5+[3, 9]

    def check(w, chosen, length):
        if length > inf:
            assert chosen is None
            return
        keys = chosen['components']
        assert chosen['length'] == len(set(keys)) == len(keys) == length
        assert chosen['generic_periods'] == [components[i][2] for i in keys]
        assert len(w) == len(chosen['point_on'])
        assert all(i in x and i in keys for x, i in zip(w, chosen['point_on']))
        links = chosen['period_one_joints']
        assert len(links) == length-1
        seen = {keys[0]}
        for i, j, support in links:
            assert i in seen and j not in seen and j in keys
            assert i in support and j in support and 1 in periods[support]
            seen.add(j)
        assert seen == set(keys)

    counts = Counter()
    for (x, i), (y, j) in product(TYPES, repeat=2):
        inputs = (f'{x}:{i}', f'{y}:{j}')
        length = 1+min(dist[p, q] for p, q in product(x, y))
        check([x, y], shortest(*inputs), length)
        check([x, y], network(inputs), length)
        if (i, x) < (j, y):
            counts[i, j, length] += 1
    rows = {f'{i},{j}': [counts[i, j, d] for d in [1, 2, 3, inf+1]]
            for i, j in [(1, 1), (1, 2), (1, 4), (2, 2), (2, 4)]}
    assert rows == census() == {
        '1,1': [528, 363, 22, 465], '1,2': [49, 156, 20, 146],
        '1,4': [7, 32, 4, 10], '2,2': [5, 5, 1, 10], '2,4': [3, 2, 0, 2]}
    assert list(map(sum, zip(*rows.values()))) == [592, 558, 47, 633]
    for part in parts:
        s = [w for w in labels if set(w) <= part]
        check(s, network(s), len(part))  # all singletons are compulsory
    # For singleton demands the optimum is either their number or one more:
    # each nonsingleton part has a universal vertex.
    total = 0
    for part in parts:
        for n in range(1, len(part)+1):
            for subset in combinations(sorted(part), n):
                connected = all(any(dist[i, j] == 1 for i in side
                                    for j in set(subset)-set(side))
                                for r in range(1, n) for side in combinations(subset, r))
                check(subset, network(subset), n+int(not connected))
                total += 1
    print('Ordered types including diagonal:', len(TYPES)**2,
          'Connected-group singleton inputs:', total, 'Rows:', rows)


def check_jets(t, variables, forms, nodes):
    params, primitive, orders = interpolate(t, variables, forms, nodes)
    primitive_polys = list(set(primitive))
    assert sp.degree(sp.gcd_list(primitive_polys, t, domain='QQ'), t) == 0
    for (c, q, n), a in zip(nodes, orders):
        env = dict(zip(variables, map(sp.sympify, q)))
        local = [sp.cancel(sp.sympify(f).xreplace(env)/t**a) for f in forms]
        global_ = [z.subs(t, t+c) for z in primitive]
        pivot = next(i for i, x in enumerate(local) if x.subs(t, 0))
        assert global_[pivot].subs(t, 0)
        for x, y in set(zip(local, global_)):
            minor = sp.expand(local[pivot]*y-x*global_[pivot])
            assert all(minor.coeff(t, j) == 0 for j in range(n+1))
    return params, primitive, orders


def elliptic():
    k = field(4)
    t, h = sp.symbols('t h')
    nodes = [(0, (t,), 2), (1, (1,), 0), (2, (2,), 0)]
    params, primitive, orders = check_jets(t, [h], [h, h**3], nodes)
    assert params == (t,) and primitive == (1, t**2) and orders == (1, 0, 0)
    for sign in (1, -1):
        top = lambda w: chart(4, sign, (k.one, k.one, w))[1]
        j = top(k.zero)
        z = top(k.one)-j
        assert j.hstack(z).rank() == 2
        for c, _, _ in nodes:
            diag = _join(_eye(3, k), k.convert(c))
            raw = top(k.one)
            for pos in range(4):
                raw = slot(raw, diag, pos)
            x, y = [k.convert(f.subs(t, c)) for f in primitive]
            value = j.scalarmul(x)+z.scalarmul(y)
            assert raw.is_zero_matrix == (c == 0)
            assert _same(raw, value.scalarmul(k.convert(c)))
            assert _same(value, top(k.convert(c**2)))
    print('Both quartic signs: raw zero at 0, two-jet [1,t^2], all three values OK')


def split():
    t, u, v = sp.symbols('t u v')
    w = split_window(*boundary_blocks(u, v))
    forms = [sp.cancel((1+u*v)*x) for x in w]
    nodes = [(0, (t, 0), 1), (1, (1, 0), 1), (2, (2, 1), 0)]
    (a, b), primitive, orders = check_jets(t, [u, v], forms, nodes)
    assert orders == (0, 0, 0)
    recovered = []
    for c, _, _ in nodes:
        x, y = a.subs(t, c), b.subs(t, c)
        assert x*y not in (-1, 1)
        block = boundary_blocks(x, y)
        actual = sp.Matrix(16, 16, primitive).subs(t, c)
        assert actual.rank() == 6
        assert sp.Matrix.hstack(actual.reshape(256, 1),
                                split_window(*block).reshape(256, 1)).rank() == 1
        edge = split_edge(block[0])
        assert edge.row_join(actual).rank() == 6
        recovered.append(recover(edge))
    assert recovered == [('mixed', 2), ('jordan', None), ('extra', -sp.Rational(1, 9))]
    print('Split interpolation:', (a, b), 'Recovered keys:', recovered)


if __name__ == '__main__':
    graph_checks()
    elliptic()
    split()
