"""Cross-check unmarked recognition and both outer frames over quadratic fields."""
import argparse
from itertools import product

from flint import fmpq, fmpq_poly
from sympy import Matrix, eye

from edge_field import I, ZERO, Linear, edges_of, exact, pointed, rotate, sparse, top_tests
from edge_sites import pair, section, support
from finite_completion import (_center_certificate, check_edge, complete, np, places,
                               rank_rejection, residue_value)
from marked_edge_completion import columns
from verify_cyclic_five_double_point_as import relations
from verify_edge_transport import single_site
from verify_finite_rank_recognition import binary_sample, nodal, symmetric_sample, walsh_sample
from verify_marked_edge_completion import examples


def rational_top(w):
    # Input relations span the first cut of w. Put that cut in the middle.
    top = [fmpq_poly(fmpq(str(x))) for x in w]
    for _ in range(3):
        top = rotate(top)
    return top


def compare_outer(field, source, target):
    """Outer matrices on 01 and 23. Test all 256 coordinates after solving."""
    source_edges = edges_of(source, field)
    target_edges = edges_of(target, field)

    def outer(slot):
        free, proj = field.quotient(target_edges[slot], 16)
        assert len(free) == 10

        def at(i, b):
            return 4*i+b if slot == 0 else 4*b+i

        def equations():
            for r in source_edges[slot]:
                for j in range(10):
                    yield [sum((field.times(proj[at(i, b)].get(j, ZERO),
                                            r.get(at(k, b), ZERO)) for b in I), ZERO)
                           for i, k in product(I, repeat=2)]
        line, = field.kernel(equations(), 16)
        assert len(field.echelon(sparse(line[4*j:4*j+4]) for j in I)) == 4
        return line

    g, h = outer(0), outer(2)
    moved = [sum((field.times(field.times(g[4*a+i], h[4*b+j]), source[64*i+4*m+j])
                  for i, j in product(I, repeat=2)), ZERO)
             for a, m, b in product(I, range(16), I)]
    k = next(i for i, x in enumerate(moved) if x)
    scale = field.times(target[k], field.inverse(moved[k]))
    assert scale and all(field.times(y, scale) == z for y, z in zip(moved, target, strict=True))


def unpack(result):
    def polynomial(row):
        return fmpq_poly([fmpq(x) for x in row])

    field = Linear(polynomial(result['modulus']))
    top = [polynomial(row) for row in result['tensor']]
    assert len(top) == 256 and all(x.degree() < field.degree for x in top)
    return field, top


def pure_rows(count):
    rows = Matrix([
        [-2, 2, 2, -1, 0, 0, 0, -2, 1, 0, 1, 1, 1, -2, 0, -1],
        [0, 0, 0, 0, 2, -1, -1, 2, 0, -1, -2, -2, -2, 2, 0, -2],
        [-2, 0, -1, 1, 1, 2, 1, 2, -2, -2, 2, 2, 0, -1, -2, 1],
        [2, -1, 0, 1, 2, -1, 1, 0, 2, 0, -2, -2, -2, 0, 0, -2],
        [-2, -1, 1, -2, 2, 2, -2, 1, 1, -1, 2, 1, 1, 0, 1, 1]])
    return eye(16)[[5*i for i in range(count)], :].col_join(rows[:6-count, :])


def verify(*, full=False):
    for name, r, expected in [
            ('CI', next(examples())[1], ['B']), ('one', single_site(), ['B']),
            ('cyclic', relations(-4), ['B']), ('symmetric', columns(symmetric_sample().columnspace()).T, ['B']),
            ('nodal', columns(nodal(3).columnspace()).T, ['B']),
            ('intersection', columns(nodal(-2).columnspace()).T, ['B', 'W']),
            ('one quotient', columns(binary_sample(False).columnspace()).T, []),
            ('two quotients', columns(binary_sample(True).columnspace()).T, [])]:
        result = complete(r, window=True)
        assert result['finite'] and result['alternation_rank'] == 20
        assert result['geometric_as'] == bool(expected) and result.get('memberships', []) == expected
        if expected:
            field, top = unpack(result)
            assert field.degree == 1 and check_edge(field, edges_of(top, field), r)
        print(name, expected, flush=True)

    assert complete(list(examples())[-1][1]) == dict(finite=False, geometric_as=None)
    for i in (1, 2, 3):
        result = complete(pure_rows(i))
        assert result['test'] == 'singular-gram-kernel' and result['alternation_rank'] == 21-i
    print('Pure relations, alternation ranks 20, 19, 18', flush=True)

    w = walsh_sample()
    r = columns(w.columnspace()).T
    d = support(section(r))
    factors = d.factors()
    assert [(q.degree(), e) for q, e in factors] == [(2, 1), (2, 1), (16, 1)]
    for q, _ in factors[:2]:
        field = Linear(q)
        a, b = pair(r, d, q)
        assert rank_rejection(r, a, b, q) is None
        top = pointed(r, a, b, field)
        edges = edges_of(top, field)
        assert check_edge(field, edges, r) and top_tests(top, field)
        compare_outer(field, rational_top(w), top)
        if np is not None:
            p, root, direction = _center_certificate(top, field, edges)
            assert (p, root) in places(q) and not residue_value(q, p, root)
            print(q, 'center certificate', p, root, direction, flush=True)
        if full or np is None:
            direction = exact(top, field, edges)
            assert direction is not None
            print(q, 'characteristic zero', direction, flush=True)

    if np is not None:
        result = complete(r, window=True)
        assert result['memberships'] == ['W'] and result['test'] == 'residue-center'
        field, top = unpack(result)
        compare_outer(field, rational_top(w), top)
    for i, j in [(0, 1), (1, 1), (3, 0), (3, 3)]:
        changed = r.copy()
        changed[i, j] += 1
        for use_places in (True, False):
            result = complete(changed, use_places=use_places)
            assert not result['geometric_as'] and result['finite']
            assert result['test'] == ('rank-48' if use_places and np is not None else 'fixed-mark')
    print('Four deformations rejected in characteristic zero and with the place test enabled')


if __name__ == '__main__':
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='also run both slow characteristic-zero cuts')
    verify(full=parser.parse_args().full)
