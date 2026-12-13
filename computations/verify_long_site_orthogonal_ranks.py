"""Nonzero lowest weight. Exact rank bounds over Q."""

from itertools import product
from verify_long_site_orthogonal import inputs, parts, groups, columns, run, sing, s


def matrix(name, M):
    return f"matrix {name}[{M.rows}][{M.cols}]={sing(M)};"


def data():
    a, o, Y, _ = inputs()
    k, l, h, r, t = s.symbols("k l h r t")
    sub = {a[7]: h, a[9]: k + r, a[13]: l + t, a[14]: r, a[15]: t}
    pos = [a[i] for i in parts[2]]
    mid = [a[i] for i in parts[1]]
    Y = Y.xreplace(sub)
    o = o.xreplace(sub)
    J = o.jacobian(mid)
    assert (o - J * s.Matrix(mid)).expand().is_zero_matrix
    return a, [k, l, h, r, t], Y, J, pos, mid


def strata(n, Y, J, p, z):
    k, l, h, r, t = n
    N = Y.xreplace(dict.fromkeys(p + z, 0))
    src = ["ring RR=0,(k,l,h,r,t),dp;option(redSB);"]
    blocks = []
    for j in range(3):
        B = N.extract(groups[j], columns[j])
        blocks.append(B)
        assert B.to_DM().rank() == [3, 8, 3][j]
        assert all(B.subs(w, 0).to_DM().rank() == [2, 6, 2][j] for w in (k, l))
        name = "B%d" % j
        src.append(matrix(name, B))
        for i in range(1, B.rows + 1):
            src.append(f"ideal I{j}{i}=std(minor({name},{i}));")
    src += [
        "ideal K=k*l;",
        "ideal D=intersect(ideal(k,r,h*(h-l)),ideal(l,t,h*(h+k)),ideal(k,l,r*t*(2*h^2-r*t)));",
        "ideal B;ideal Z0=0;",
        matrix("J", J),
        "dim(std(minor(J,2)));",
        "ideal E=ideal(3*h+2*k-l+r+t)*ideal(k,l,h^2-r*t);",
        "size(reduce(E^3,std(minor(J,3))));",
    ]
    exp = [0, 0]
    for bound, name in [(9, "D"), (11, "K")]:
        for i, j, b in product(range(4), range(9), range(4)):
            if i + j + b != bound:
                continue
            ideals = [
                "I%d%d" % (m, w + 1) if w != 8 else "Z0"
                for m, w in enumerate((i, j, b))
            ]
            src.append(f'B=std({"+".join(ideals)});size(reduce({name}^3,B));')
            exp.append(0)
    run(src, exp)
    A, _, C = blocks
    M = Y.extract(groups[2], columns[0])
    for sub, x, y in [
        ({k: 0}, [0, l, 2 * r, 0], [-1, 0, 1, 0]),
        ({l: 0}, [0, 0, 1, 0], [-t, -k, t, 0]),
    ]:
        x, y = s.Matrix(x), s.Matrix(y)
        assert (A.subs(sub) * x).expand().is_zero_matrix
        assert (y.T * C.subs(sub)).expand().is_zero_matrix
        assert (y.dot(M * x)).expand() != 0
        print(s.factor(y.dot(M * x)))
    for row in [
        [0, 3, 7, 11, 17],
        [0, 3, 7, 11, -29],
        [2, 0, 7, 11, 17],
        [2, 0, 7, 11, -36],
        [0, 3, 7, 0, 17],
        [0, 3, 7, 0, -18],
        [2, 0, 7, 11, 0],
        [2, 0, 7, -25, 0],
    ]:
        sub = dict(zip(n, row))
        U = N.xreplace(sub)
        assert U.rank() == 10
        L = s.Matrix.hstack(*U.T.nullspace()).T
        R = s.Matrix.hstack(*U.nullspace())
        P = L * Y.xreplace(sub).xreplace(dict.fromkeys(z, 0)) * R
        height = s.Matrix.hstack(*(s.Matrix(list(P)).diff(w) for w in p)).rank()
        val = P.xreplace(dict(zip(p, [3, 7, 11, 13]))).rank()
        print(row, J.xreplace(sub).rank(), height, val)
        assert height >= (1 if 0 in row[-2:] else 2) and val >= 2


def small(n, Y, J, p, z):
    u = s.Symbol("u")
    cases = [
        (
            [0, 1, 0, 0, u],
            [(13, 1), (1, 7), (8, 0), (13, 6), (9, 9), (0, 9), (6, 4), (8, 3)],
            [4, 6],
        ),
        (
            [0, 1, 1, 0, u],
            [(4, 1), (1, 2), (5, 10), (1, 9), (5, 0), (9, 2), (0, 8), (3, 2)],
            [4, 6],
        ),
        (
            [1, 0, 0, u, 0],
            [(4, 1), (3, 14), (1, 2), (2, 1), (1, 6), (10, 6), (6, 8)],
            [-1, 4, 6],
        ),
        (
            [1, 0, -1, u, 0],
            [(4, 4), (3, 14), (3, 2), (4, 7), (3, 2), (11, 8), (10, 6)],
            [-1, 4, 6],
        ),
        (
            [0, 0, 1, u, 0],
            [(4, 1), (1, 2), (1, 7), (8, 10), (12, 8), (4, 8)],
            [2, 2, 5, 6],
        ),
        (
            [0, 0, 1, 0, u],
            [(4, 1), (1, 2), (5, 7), (1, 9), (7, 9), (11, 8)],
            [2, 2, 5, 6],
        ),
        (
            [0, 0, u, 1, 2 * u * u],
            [(7, 1), (5, 0), (0, 13), (0, 7), (7, 2), (3, 8)],
            [4, 4, 4, 6],
        ),
        (
            [0, 0, 0, 0, 1],
            [(7, 8), (13, 2), (4, 7), (13, 2), (11, 8), (11, 4)],
            [4, 4, 4, 8],
        ),
    ]
    for row, pivots, expected in cases:
        sub = dict(zip(n, row))
        Z = Y.xreplace(sub)
        for i, j in pivots:
            assert Z[i, j].is_number and Z[i, j] != 0
            Z = (Z - Z[:, j] * Z[i, :] / Z[i, j]).expand()
            Z.row_del(i)
            Z.col_del(j)
        Z = (256 * Z).expand()
        assert all(w.as_numer_denom()[1] == 1 for w in Z)
        vs = ([u] if any(u in s.sympify(q).free_symbols for q in row) else []) + p + z
        src = [
            f"ring R=0,({sing(vs)}),dp;option(redSB);",
            matrix("Z", Z),
            matrix("H", Z[:-2, :-2]),
            f"ideal G=std(ideal({sing(J.xreplace(sub)*s.Matrix(z))}));Z=reduce(Z,G);H=reduce(H,G);",
        ]
        for i in range(1, len(expected) + 1):
            name = "H" if i == len(expected) else "Z"
            src.append(f"dim(std(G+minor({name},{i})));")
        run(src, expected)


if __name__ == "__main__":
    args = data()[1:]
    strata(*args)
    small(*args)
