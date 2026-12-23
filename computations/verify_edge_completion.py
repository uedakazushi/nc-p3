"""Check unmarked AS recognition including moving, nonsplit closed points."""
import argparse

from flint import fmpq, fmpq_poly
from sympy import Matrix, eye

from edge_completion import complete, graph, positive
from edge_field import I, ZERO, edges_of, pointed
from edge_sites import pair, section, support
from finite_completion import check_edge
from verify_finite_completion import examples, unpack


def anisotropic():
    e = eye(16)
    return Matrix.vstack(
        *[e[4*i+j, :]-e[4*j+i, :] for i in (0, 1) for j in (2, 3)],
        sum((e[5*i, :] for i in I), Matrix.zeros(1, 16)),
        e[11, :]-e[14, :]-2*e[1, :]+2*e[4, :])


def cyclic():
    # Trace from Q(zeta_5). Four adjacent ordered pairs and two opposite pairs.
    def trace(n):
        return 4 if n % 5 == 0 else -1

    def entry(a, k):
        u, v = divmod(k, 4)
        if a < 4:
            return trace(a+u+2*v)-2*trace(a+2*u+v)
        return trace(a-4+u-v)+trace(a-4-u+v)

    return Matrix(6, 16, entry)


def perturbed():
    rows = list(examples())[-1][1].copy()
    rows[0, 10] += 1
    return rows


def unpack_point(answer):
    return [fmpq_poly([fmpq(c) for c in row]) for row in answer['successor_first']]


def right(edge, x, field):
    m = [[sum((field.times(x[i], row.get(4*i+j, ZERO)) for i in I), ZERO)
          for j in I] for row in edge]
    y, = field.kernel(m, 4)
    return y


def normalize(v, field):
    inv = field.inverse(next(c for c in v if c))
    return [field.times(c, inv) for c in v]


def check(rows, answer, data, factor):
    assert not answer['finite'] and answer['geometric_as']
    field, top = unpack(answer)
    q, e = factor
    assert field.q == q and answer['local_length'] == e
    edges = edges_of(top, field)
    assert check_edge(field, edges, rows) and all(graph(edge, field) for edge in edges)
    a, b = pair(rows, data, q)
    # Start on the given edge. Apply the other three incidence maps in order.
    x = right(edges[1], a, field)
    assert normalize(x, field) == normalize(b, field)
    for j in (2, 3, 0):
        x = right(edges[j], x, field)
    assert normalize(x, field) == normalize(unpack_point(answer), field)
    return normalize(x, field) == normalize(a, field)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='include a moving quartic field')
    args = parser.parse_args()
    assert __debug__
    for name, rows in [*examples(), ('anisotropic', anisotropic())]:
        data = support(section(rows))
        factor = data.factors()[0]
        if name == 'finite CI':
            assert complete(rows)['memberships'] == ['B']
            continue
        exact = positive(rows, data, factor, window=True, use_places=False, try_fixed=False)
        is_fixed = check(rows, exact, data, factor)
        assert is_fixed == (name != 'skew 2')
        assert exact['layer'] == (5 if name == 'thick plane' else 4)
        result = complete(rows, window=True)
        assert check(rows, result, data, factor) == is_fixed
        assert result['test'] == ('fixed' if is_fixed else 'lift')
        print(name, 'layer', exact['layer'], 'fixed', is_fixed, flush=True)
    assert 'below three' in complete(eye(16)[:6, :])['failure']
    outcome = complete(perturbed(), use_places=False)
    assert not outcome['finite'] and not outcome['geometric_as']
    assert outcome['failure'].endswith('EMPTY')
    rows = cyclic()
    data = support(section(rows))
    factors = data.factors()
    assert [(list(q), e) for q, e in factors] == [([5, -5, 1], 1), ([25, -25, 15, -5, 1], 1)]
    assert check(rows, complete(rows, window=True), data, factors[0])
    print('cyclic: quadratic fixed mark', flush=True)
    if args.full:
        fixed = positive(rows, data, factors[0], window=True, try_fixed=False)
        assert fixed['test'] == 'lift' and check(rows, fixed, data, factors[0])
        result = positive(rows, data, factors[1], window=True)
        assert result['test'] == 'lift' and len(result['primes']) == 2
        assert not check(rows, result, data, factors[1])
        field, _ = unpack(result)
        a, b = pair(rows, data, field.q)
        assert pointed(rows, a, b, field) is None
        # In this basis the original relations also give the four successive maps.
        rel = [{k: fmpq_poly(int(c)) for k, c in enumerate(row) if c} for row in rows.tolist()]
        for _ in range(3):
            b = right(rel, b, field)
        assert normalize(b, field) == normalize(unpack_point(result), field)
        print('cyclic: moving quartic mark', result['primes'], result['layers'], flush=True)


if __name__ == '__main__':
    main()
