"""Compare the transport module with point shifts in the reconstructed windows."""
from itertools import combinations

from sympy import Matrix, eye, kronecker_product as kron

from edge_transport import Outside, chart, pencil, transport
from marked_edge_completion import columns, finite_support, recover
from verify_marked_edge_completion import examples, transform


def single_site():
    e = eye(16)
    rows = Matrix.vstack(*[e[4*i+j, :]+e[4*j+i, :] for i, j in combinations(range(4), 2)])
    for i, k in [(0, 3), (1, 1), (4, 2)]:
        rows[i, :] -= e[5*k, :]
    return rows


def tangent_rank(maps):
    """Restrictions of the three first variations to kernel and cokernel."""
    a = maps[0]
    left = columns(a.T.nullspace()).T
    right = columns(a.nullspace())
    return columns([(left*m*right).reshape(left.rows*right.cols, 1)
                    for m in maps[1:]]).rank()


def forward(w, c):
    # Input is the second coordinate, at position 2. Evaluate relations at
    # positions 23, 30 and 01, so the output is the new first coordinate.
    middle = Matrix(16, 16, lambda i, j: w[4*(j % 4)+i//4, 4*(i % 4)+j//4])
    x = c
    for a in (w.T, middle.T, w):
        line, = (kron(x, eye(4))*columns(a.columnspace())).T.nullspace()
        x = line.T
    return x/next(y for y in x if y)


def verify():
    a = Matrix([[1, 0, 0, 1], [2, 1, 0, 0], [0, 2, 1, 0], [0, 0, 3, 1]])
    b = a.T
    single = single_site()
    assert len(finite_support(single)['modulus']) == 2
    e = eye(4)[0, :]
    data = pencil(single, e)
    assert [tangent_rank(m) for m in [data.ev, data.lin]] == [0, 3]
    print('Length 20 at one point: tangent dimensions 3, 0', flush=True)
    for name, r in [('one site', single), *examples()]:
        second = e if name != 'skew 2' else Matrix([[1, 1, 0, 0]])
        first, w = transport(r, second)
        assert first == forward(w, second)
        data = pencil(r, second)
        # Deliberately use the QQ module in every chart, including the fixed cases.
        for i, x in enumerate(first):
            expected = first/x if x else None
            assert chart(data, i) == expected
        if name == 'skew 2':
            assert first == Matrix([[1, 2, 0, 0]])
            q = Matrix([[2, 1, 0, 0]])
            assert kron(q, second)*r.T == Matrix.zeros(1, 6)
            assert recover(r, q) is None and data.at(q).rank() == 48
            assert chart(data, 0, 65521) == first
        changed = (r*kron(a, b).T).as_mutable()
        changed[1, :] += 3*changed[0, :]
        c = second*b.inv()
        pp, ww = transport(changed, c)
        assert pp == forward(ww, c)
        assert pp.col_join(first*a.inv()).rank() == 1
        transform(kron(eye(4), a)*w*kron(b, eye(4)).T, ww)
        print('Four charts and two independent frames:', name, list(first), flush=True)

    r = next(examples())[1]
    for index in (5, 7, 9, 10, 13, 14):
        changed = r.copy()
        changed[0, index] += 3
        try:
            first, w = transport(changed, e)
        except Outside as exc:
            assert index in (7, 9, 13, 14) and str(exc) == 'non-fixed mark on a finite edge'
        else:
            assert index in (5, 10) and first == forward(w, e)
    print('Six changes to a finite edge: two completions and four rejections')


if __name__ == '__main__':
    assert __debug__
    verify()
