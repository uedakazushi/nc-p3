"""Check ordinary classes by rational traces, permutations and marked degrees."""
import argparse
from itertools import permutations
from math import prod

from flint import fmpq_poly
from sympy import Integer, Rational, sqrt

from edge_classes import _poly, classify
from edge_comparison import Edge
from edge_field import ONE
from edge_odd import OddMaps
from verify_edge_etale import direct, relations
from verify_edge_shifts import changed, nodal_edges
from verify_finite_completion import single_site
from verify_symmetric_high_orders import relations as from_quadrics, seven
from verify_symmetric_order_six import forms


def trace(value, poly):
    """Trace of a polynomial via the leading coefficient in Lagrange interpolation."""
    a = value*poly.derivative() % poly
    return a[poly.degree()-1]/poly[poly.degree()]


def check_traces(shifts, result):
    """Verify every orbit sum simultaneously over QQ without using the split prime."""
    f, x = shifts.polynomial, fmpq_poly([0, 1])
    d = f.numer()[f.degree()]
    p, q = [_poly(result[k]) for k in ('numerator', 'denominator')]
    assert q == fmpq_poly(f.numer().derivative()) and p.degree() < f.degree()
    one, v, _ = q.xgcd(f)
    assert one == ONE
    z = p*v % f
    phi = fmpq_poly([a*d**i for i, a in enumerate(result['weights'])])
    covered, classes = ONE, ONE
    rows = []
    for row in result['families']:
        g = _poly(row['polynomial'])
        assert len(g.factor()[1]) == 1 and g.gcd(classes) == ONE
        classes *= g
        e = row['orbit_size']
        h = row['degree']
        assert g.degree() == h and g[h] == 1 and row['stabilizer']*e == f.degree()
        factors = list(map(_poly, row['lift_factors']))
        assert all(len(t.factor()[1]) == 1 and t.degree() % h == 0 for t in factors)
        u = prod(factors, start=ONE)
        covered *= u
        assert u.degree() == e*h and row['minimum_lift_degree'] == min(t.degree()//h for t in factors)
        # The trace pairing on each separable class field is nondegenerate.
        a = b = ONE
        for _ in range(h):
            assert trace(a, u) == e*trace(b, g)
            assert trace(phi*a, u) == trace(x*b, g)
            a, b = a*z % u, b*x % g
        rows.append((h, e, tuple(sorted(t.degree() for t in factors))))
    assert classes.degree() == result['count'] and f == covered/covered[covered.degree()]
    return sorted(rows)


def symmetric(r):
    """The constant symmetric frame identifies all one-shifts with group elements."""
    raw = direct(r, r).record()
    assert raw['left'] == raw['right']
    shifts = OddMaps(1, _poly(raw['polynomial']), list(map(_poly, raw['left'])))
    return check_traces(shifts, classify(raw, shifts))


def partition(g):
    sizes = []
    seen = set()
    for i in range(5):
        if i not in seen:
            n = 0
            while i not in seen:
                n += 1
                seen.add(i)
                i = g[i]
            sizes.append(n)
    return tuple(sorted(sizes, reverse=True))


def exceptional():
    """Independently enumerate the affine conjugation orbits in each S5 class."""
    seen = set()
    table = {}
    for g in permutations(range(5)):
        if g in seen:
            continue
        orbit = {tuple((a*g[(j-b)*pow(a, -1, 5) % 5]+b) % 5 for j in range(5))
                 for a in range(1, 5) for b in range(5)}
        assert not seen & orbit and {partition(x) for x in orbit} == {partition(g)}
        seen.update(orbit)
        table.setdefault(partition(g), []).append(len(orbit))
    assert len(seen) == 120
    return {k: tuple(sorted(v)) for k, v in table.items()}


def check_nodal():
    x = Edge(changed(list(nodal_edges())[2]))
    for j in (1, 3):
        shifts, data = x.neighbor_maps(x, j), x.graded_classes(j)
        assert check_traces(shifts, data) == [(2, 1, (2,))]
        f = _poly(data['families'][0]['polynomial'])
        assert (Rational(str(f[1]**2-4*f[0]))/2).is_positive
        assert sqrt(Rational(str(f[1]**2-4*f[0]))/2).is_Rational
    print('Nodal in two frames, both orientations, two conjugate classes', flush=True)


def verify(large):
    check_nodal()
    assert symmetric(single_site()) == [(1, 1, (1,)), (4, 1, (4,))]
    print('Single site, degrees 1 and 4', flush=True)
    for s, pattern in [(-4, (5,)), (Integer(32), (1, 4))]:
        expected = [(1, 1, (1,)), (1, 4, (4,))]+[(1, 5, pattern)]*3
        assert symmetric(relations(s)) == expected
        print('Affine group, parameter', s, 'multiplier degrees', pattern, flush=True)
    v = symmetric(from_quadrics(seven()))
    assert [a[:2] for a in v] == [(1, 1), (1, 7), (1, 7), (2, 3)]
    print('Group of order 21', v, flush=True)
    w = symmetric(from_quadrics(forms(1, -2)))
    assert [a[:2] for a in w] == [(1, i) for i in (1, 1, 3, 3, 6, 6, 6, 6, 8, 8)]
    assert sorted(d[0] for _, _, d in w) == [1]*6+[2]*4
    print('Group of order 48, ten rational classes, six marked over QQ', flush=True)
    table = exceptional()
    print('Affine conjugacy orbits in S5', table, flush=True)
    if large:
        for s in (16, Rational(-16, 9)):
            data = symmetric(relations(s))
            assert data == sorted((1, sum(v), v) for v in table.values())
            print('S5', s, 'seven rational classes, marked degrees', sorted(v[0] for _, _, v in data),
                  flush=True)


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--large', action='store_true', help='also solve the two S5 stabilizers')
    verify(parser.parse_args().large)
