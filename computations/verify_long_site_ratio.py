"""Four nonzero directions at ratio one. Minors on two projective sections."""

from verify_long_site_slice import (
    s,
    e,
    third,
    compress,
    verify,
    compile_cpp,
    TemporaryDirectory,
)
from verify_long_site_orthogonal import run, sing
from itertools import product

corners = [0, 3, 5, 8]
pairs = [[2, 10], [7, 11], [4, 13], [6, 14]]
center = [1, 9, 12]
ms = [e] * 4


def inputs():
    v, o, Y = third(ms)
    assert len(v) == 15 and (o[2] - 2 * (o[0] + o[1])).expand() == 0
    a = s.symbols("a:15")
    rename = dict(zip(v, a))
    return a, o[:2, :].xreplace(rename), compress(Y, v).xreplace(rename), v


def small(a, Y):
    # Check that row weight minus column weight equals the entry weight.
    u = s.symbols("r:16")
    v = s.symbols("c:16")
    m = s.Matrix(
        [
            u[i] - v[j] - z
            for i, j in product(range(16), repeat=2)
            for z in Y[i, j].free_symbols
        ]
        + [v[0]]
    )
    H = s.Matrix.hstack(*m.jacobian(a + u + v).nullspace())

    def wt(i):
        return tuple(H[i, 1:])

    assert H.cols == 3 and H[:15, 0] == s.ones(15, 1)
    assert [wt(i) for i in corners] == [(0, -1), (2, -1), (-2, 1), (-4, 1)]
    for ix, w in zip(pairs + [center], [(1, -1), (-3, 1), (0, 0), (-2, 0), (-1, 0)]):
        assert all(wt(i) == w for i in ix)
    for i in corners:
        assert Y.diff(a[i]).rank() == 6
    for ix in pairs + [center]:
        var = [a[i] for i in ix]
        M = compress(Y.xreplace(dict.fromkeys(set(a) - set(var), 0)), var)
        sizes = [4, 6] if ix == center else [6]
        run(
            [f"ring rr=0,({sing(var)}),dp;", f"matrix A[{M.rows}][{M.cols}]={sing(M)};"]
            + [f"dim(std(minor(A,{j})));" for j in sizes],
            [0, 1] if ix == center else [0],
        )


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upper", action="store_true",
                        help="r >= 10 only on the full base, use verify_long_site_square.py for lower ranks")
    args = parser.parse_args()
    a, o, Y, _ = inputs()
    small(a, Y)
    with TemporaryDirectory() as tmp:
        exe = compile_cpp(tmp)
        verify(exe, a, o, Y, 13, 4, 0)
        for r in range(7 if args.upper else 6, 9):
            verify(exe, a, o, Y, r, 13 - r, 4 if r == 6 else 0, corners)
        for r in range(12, 9 if args.upper else 5, -1):
            verify(exe, a, o, Y, r, 16 - r, 8 if r == 10 else 0)
