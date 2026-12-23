"""Check point pairs over every residue field and the local layers of a finite slice."""
from flint import fmpq, fmpq_poly
from sympy import Matrix, Rational, eye, kronecker_product as kron

from edge_sites import describe, section, support
from edge_transport import transport
from marked_edge_completion import columns, finite_support, finite_support_gram
from verify_cyclic_five_double_point_as import relations
from verify_edge_transport import forward, single_site
from verify_finite_rank_recognition import nodal, symmetric_sample, walsh_sample
from verify_marked_edge_completion import examples


def plane_slice():
    # A line skew to all six coordinate lines, then a transverse plane.
    rows = list(examples())[-1][1]
    vandermonde = Matrix(4, 4, lambda i, j: (j+1)**i)
    return rows*kron(vandermonde, eye(4)).T


def cases():
    for (name, rows), expected in zip(examples(), [
            [(1, 1), (1, 1), (6, 1), (12, 1)], [(1, 1)]*2, [(1, 3)],
            [(1, 1)], [(1, 1)]], strict=True):
        yield name, rows, expected
    yield 'one', single_site(), [(1, 20)]
    yield 'cyclic', relations(-4), [(10, 2)]
    yield 'six lines', plane_slice(), [(1, 1)]*6
    yield 'Walsh', columns(walsh_sample().columnspace()).T, [(2, 1), (2, 1), (16, 1)]
    for name, w in [('nodal', nodal(3)), ('symmetric', symmetric_sample())]:
        yield name, columns(w.columnspace()).T, [(20, 1)]


def decoded(a):
    return fmpq_poly([fmpq(x) for x in a])


def check_pair(rows, data, record):
    # Re-read the emitted coefficients. Evaluate the six equations on the
    # tensor product of the two points, without reusing any evaluation matrix.
    h = decoded(record['modulus'])
    a = list(map(decoded, record['first']))
    b = list(map(decoded, record['second']))
    assert sum(x*data.section.linear**i for i, x in enumerate(a)) == 1
    assert (sum(x*data.separator**i for i, x in enumerate(a))-fmpq_poly([0, 1])) % h == 0
    assert next(x for x in b if x) == 1
    ab = [(x*y) % h for x in a for y in b]
    assert all(not sum(z*fmpq(str(c)) for z, c in zip(ab, row)) for row in rows.tolist())
    return h


def verify():
    for name, r, expected in cases():
        d = support(section(r))
        out = describe(r, d, all_pairs=True, hilbert=True)
        assert out['residue_degrees_and_lengths'] == [list(z) for z in expected]
        assert out['length'] == sum(q*n for q, n in expected)
        assert out['support_size'] == sum(q for q, n in expected)
        assert out['entire_finite_edge'] == (out['length'] == 20)
        product = fmpq_poly([1])
        for (q, n), record, layers in zip(expected, out['pairs'], out['local_hilbert_functions'],
                                           strict=True):
            h = check_pair(r, d, record)
            assert q == h.degree() and record['local_length'] == n
            product *= h
            if name == 'one':
                assert layers == [1, 3, 3, 2, 2, 2, 2, 1, 1, 1, 1, 1]
            else:
                assert layers == [1]*n
        assert product == d.modulus
        if name in ('finite CI', 'cyclic'):
            assert finite_support_gram(r) == finite_support(r)
        if name == 'six lines':
            assert d.section.basis == eye(4)[:, :3]
        if 'transport_input' in out:
            c = Matrix([[Rational(x) for x in out['transport_input']['second']]])
            first, w = transport(r, c)
            assert first == forward(w, c)
        else:
            assert expected[0][0] > 1
        print(name, expected, out['local_hilbert_functions'], flush=True)


if __name__ == '__main__':
    assert __debug__
    verify()
