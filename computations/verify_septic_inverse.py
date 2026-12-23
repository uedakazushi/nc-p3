"""All admissible supports, all limit types, and exact inverse examples over QQ."""
from collections import Counter

import sympy as sp

from septic_inverse import (SWAP, _matches, _support, faces, graded_sizes, limits,
                            orbit_key, ordered_edge, recover, representative)
from septic_rational import Septic
from verify_septic_twist_classes import DELTA, NAMES, V, clique_sizes, y_equations


def frames():
    left = sp.Matrix([[2, 1, 0, -1], [0, 3, 1, 0], [0, 0, 1, 0], [1, 0, 2, 1]])
    right = sp.Matrix([[-1, 1, 1, 2], [0, -4, 0, 3], [0, 1, 1, 0], [0, 0, 2, 1]])
    change = sp.Matrix(6, 6, lambda i, j: (i+j+1)**i)
    assert left.det() and right.det() and change.det()
    return sp.kronecker_product(left, right), change


def exchanged(active):
    return tuple(sorted(SWAP[i] for i in active))


def support_type(mask):
    """0 closed, 1 ray, 2 half-plane, 3 pointed and paired, 4 pointed and unpaired."""
    keep = faces(mask)
    if len(keep) == 1:
        return 0
    if len(keep) == 2:
        if keep[0] == (6,):
            return 1
        assert keep[0] in [(1, 4), (3, 5), (1, 4, 6), (3, 5, 6)]
        return 2
    assert len(keep) == 4 and keep[0] == (6,) and len(keep[1]) == len(keep[2]) == 2
    return 3 if exchanged(keep[1]) == keep[2] else 4


def support_counts():
    counts, fixed, exceptions = Counter(), Counter(), set()
    for mask in range(256):
        data = _support(mask)
        if data is None:
            continue
        active, _, _, has_x, paired, _ = data
        kind = support_type(mask)
        counts[kind] += 1
        assert paired == (exchanged(active) == tuple(active))
        fixed[kind] += int(paired)
        if not has_x and kind:
            exceptions.add(''.join(NAMES[i] for i in active))
            assert kind == 3
            if paired:
                f, _, g, _, d, e, _, _ = V
                v = -e**3*g**2/(d**3*f**2)
                tests = y_equations(data, V)
                if 4 in active:
                    assert set(map(sp.cancel, tests)) == {v, 1/v}
                else:
                    assert set(tests) == {1}
    assert exceptions == {'fgtl', 'fgdtl', 'fgetl', 'fgdetl'}
    assert [counts[j] for j in range(5)] == [100, 7, 40, 11, 34]
    assert [fixed[j] for j in range(5)] == [12, 1, 0, 7, 0]
    print('supports, J-fixed and modulo J')
    for i, label in enumerate(['linear', 'ray', 'half-plane', 'paired', 'unpaired']):
        print(label, counts[i], fixed[i], (counts[i]+fixed[i])//2)


def inverse_examples():
    first, last = frames()
    counts = Counter()
    for mask in range(256):
        data = _support(mask)
        if data is None:
            continue
        v = tuple(sp.Integer(i+1) if i in data[0] else sp.S.Zero for i in range(8))
        assert DELTA(*v)
        edge = first*ordered_edge(v)*last
        result = recover(edge)
        key = orbit_key(result.values)
        assert key == orbit_key(v)
        assert orbit_key(recover(representative(*key)).values) == key
        chart = result.rational()
        if chart is not None:
            z, left, right = chart
            assert _matches(edge, left, right, z.edge())
            assert z.equivalent(Septic.ordered(v), rational=True)
        has_y = all(t == 1 for t in y_equations(data, v))
        assert graded_sizes(result.values) == clique_sizes(data, has_y)
        limit = limits(result.values)
        assert set(map(orbit_key, limit)) == set(map(orbit_key, limits(v)))
        assert all(graded_sizes(x) for x in limit[:-1])
        assert len(limit) == (1, 2, 2, 3, 4)[support_type(mask)]
        counts[len(limit)] += 1
    assert counts == {1: 100, 2: 47, 3: 11, 4: 34}
    print('Recovered', sum(counts.values()), 'examples. Orbit closure sizes:', dict(sorted(counts.items())))


def nonsplit_examples():
    # All J-invariant supports. The sum and product coordinates may
    # themselves split even when the chosen eigenletters do not.
    mu = sp.sqrt(2)
    values = (1+2*mu, 3+mu, 1-2*mu, 3-mu, 5+2*mu, 2*mu-5, mu, sp.Integer(7))
    count = nonsplit = 0
    for mask in range(256):
        data = _support(mask)
        if data is None or not data[4]:
            continue
        count += 1
        z = tuple(x if i in data[0] else sp.S.Zero for i, x in enumerate(values))
        assert sp.expand(DELTA.as_expr().xreplace(dict(zip(V, z, strict=True))))
        key = orbit_key(z)
        assert all(x.is_Rational for x in key[1])
        if any(key[1][len(key[1])//2:]):
            nonsplit += 1
        edge = representative(*key)
        assert orbit_key(recover(edge).values) == key
    print('J-invariant supports', count, 'nonsplit pairs', nonsplit)
    assert (count, nonsplit) == (20, 14)


if __name__ == '__main__':
    support_counts()
    nonsplit_examples()
    inverse_examples()
