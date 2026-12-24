"""Check the quotient maps by traces, rational identities and permutation squares."""
from __future__ import annotations

import argparse
from itertools import permutations
from types import SimpleNamespace

from flint import fmpq_poly
from sympy import Integer, Rational

from edge_classes import _poly
from edge_comparison import Edge, _inner
from edge_field import ONE, ZERO
from edge_odd import OddMaps
from edge_opposite import OppositeMaps
from edge_two_classes import two_classes
from verify_edge_adjoint import polygon
from verify_edge_classes import (check_traces, direct, forms, from_quadrics, partition, relations,
                                 seven)
from verify_edge_outer import example, real_split
from verify_edge_shifts import changed, nodal_edges
from verify_nodal_quartic_orbits import frame


def _check(one, two, a):
    def product(data):
        f = ONE
        for row in data['families']:
            f *= _poly(row['polynomial'])
        return f

    def value(m, t, f):
        def at(s):
            v = ZERO
            for x in reversed(_poly(m[s]).coeffs()):
                v = v*t % f+x
            return v

        d, u, _ = at('denominator').xgcd(f)
        assert d == ONE
        return at('numerator')*u % f

    first, second = a['graded'], a['periodic']
    check_traces(two, second)
    sq, rot = a['square'], a['rotation']
    if not one.count:
        assert not first['count'] and sq is rot is None
        return
    check_traces(one, first)
    g, h = product(first), product(second)
    t = fmpq_poly([0, 1])
    r = value(rot, t, h)
    assert value(rot, r, h) == t % h
    v = value(sq, t, g)
    assert value(rot, v, g) == v
    fixed = sum(x*row['degree'] for x, row in zip(rot['fixed'], second['families']))
    assert (r-t).gcd(h).degree() == fixed
    for i, row in enumerate(second['families']):
        f = _poly(row['polynomial'])
        z = ZERO
        for x in reversed(f.coeffs()):
            z = z*v % g+x
        assert z.gcd(g).degree() == sq['fiber_sizes'][i]*f.degree()
    assert sum((len(x['factor'])-1)*x['count'] for x in sq['marked_fibers']) == one.count


def check(edge, shift=1):
    one = edge.neighbor_maps(edge, shift)
    two = edge.opposite_maps(edge)
    a = edge._two_classes(one, two)
    _check(one, two, a)
    return a


def nodal():
    for d in [2, 4, 16]:
        a = check(Edge(frame(Integer(d), 0, 0)))
        assert a['graded']['count'] == a['periodic']['count'] == 4
        assert all(a['rotation']['fixed'])
        rows = a['square']['marked_fibers']
        assert all(item['count'] in (0, 2) for item in rows)
        costs = [item['minimum_degree'] for item in rows if item['count']
                 for _ in range(len(item['factor'])-1)]
        assert sorted(costs) == ([1, 2] if d == 16 else [2, 2])
        print('Nodal', d, 'all four fixed, two in the image', flush=True)
    a = check(Edge(changed(list(nodal_edges())[2])), 3)
    assert sorted(a['square']['fiber_sizes']) == [0, 2]
    assert a['graded']['families'][0]['degree'] == 2
    b = check(Edge(next(nodal_edges())))
    assert b['periodic']['count'] == 2


def polygons():
    for d in [-4, 4]:
        a = check(Edge(polygon(d, None, 8)))
        fam = a['periodic']['families']
        assert a['periodic']['count'] == 8
        count = sum(x*row['degree'] for x, row in zip(a['rotation']['fixed'], fam))
        assert count == (8 if d < 0 else 4)
        sizes = [s for s, row in zip(a['square']['fiber_sizes'], fam) for _ in range(row['degree'])]
        assert sorted(sizes) == [0]*6+([4, 4] if d < 0 else [2, 2])
        print('Four-gon', d, 'fixed', count, 'two-periodic classes', len(sizes), flush=True)


def nonsplit():
    for model in [example, real_split]:
        a = check(Edge(model()[0]))
        assert a['periodic']['count'] == 4
        for row in a['periodic']['families']:
            assert row['degree'] == 1 and row['orbit_size'] == 4 and row['minimum_lift_degree'] == 2
        print('Walsh, four rational classes with marked lifts of degree two', flush=True)


def symmetric(rows):
    a = direct(rows, rows)
    assert a.left == a.right
    e = SimpleNamespace(inner=_inner(rows))
    one = OddMaps.from_pair(1, a)
    two = OppositeMaps.split(a, e.inner, 'alternating')
    result = two_classes(e, a.record(), one, two)
    _check(one, two, result)
    assert all(result['rotation']['fixed'])
    return result


def large():
    # Identify every marked target by the size of its affine conjugation orbit
    # and every source factor above it by its own orbit size.
    def affine(g):
        return {tuple((a*g[(i-b)*pow(a, -1, 5) % 5]+b) % 5 for i in range(5))
                for a in range(1, 5) for b in range(5)}

    by_type, orbits = {}, {}
    for g in permutations(range(5)):
        image = tuple(g[i] for i in g)
        by_type[partition(g)] = partition(image)
        conjugates = affine(g)
        if g == min(conjugates):
            dest = min(tuple(h[i] for i in h) for h in conjugates)
            orbits.setdefault(dest, []).append(len(conjugates))
            orbits.setdefault(g, [])
    counts = sorted(list(by_type.values()).count(k) for k in by_type)
    expected = []
    for g, sizes in orbits.items():
        n = len(affine(g))
        expected.append((n, sorted(sizes)))
    for s in [16, Rational(-16, 9)]:
        a = symmetric(relations(s))
        assert sorted(a['square']['fiber_sizes']) == counts == [0, 0, 0, 1, 1, 2, 3]
        marked = a['square']['marked_fibers']
        observed = [(len(row['factor'])-1, sorted(len(f)-1 for f in row['source_factors'])) for row in marked]
        assert sorted(observed) == sorted(expected)
        print('S5', s, counts, 'marked', sorted(observed), flush=True)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--large', action='store_true')
    args = parser.parse_args()
    nodal()
    polygons()
    nonsplit()
    assert all(x == 1 for x in symmetric(from_quadrics(seven()))['square']['fiber_sizes'])
    assert sorted(symmetric(from_quadrics(forms(1, -2)))['square']['fiber_sizes']) == [0]*7+[2, 2, 6]
    if args.large:
        large()
