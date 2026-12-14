"""Two adjacent trisecant triangles and a pure Z solution. Universal Laurent elimination and a rational witness."""

from sympy import Matrix, Rational, diag
from verify_two_mark_one_line import odd_rank


def verify_family():
    # B11 may vanish. The other three entries are units, as are the
    # eigenvalues, three gaps, and four scale parameters.
    from sympy import QQ, symbols
    from sympy.polys.fields import field
    from verify_two_mark_one_line import odd_matrix

    a, c, n, u, o, v, w, r, z, G, L, J, H = symbols(
        "a c n u o v w r z G L J H", nonzero=True)
    b = symbols("b")
    A, B = diag(a, c), Matrix([[b, w], [r, z]])
    C, D = diag(n, u), diag(o, v)
    R, S = C*D, c*B + diag((a-c)*(b*z-r*w)/z, 0)
    g, l = Matrix([[0, G], [0, 0]]), diag(L, 0)
    j = Matrix([[(a-c)*n*w/(G*z), J], [0, 0]])
    h = Matrix([[0, 0], [(a-c)*o*r/(L*z), H]])
    m, i = -C.inv()*g*B, -A.inv()*j*D
    f, k = -C.T*l.T*A.inv(), -D.inv()*h.T*B.T
    odd = odd_matrix(A, B, C, D, R, S, g, h, i, j, k, l, f, m)
    names = [f"{letter}{p}{q}{t}" for letter in "XYZT"
             for p in (1, 2) for q in (1, 2) for t in (1, 2)]
    scalars, *_ = field((a, c, n, u, o, v, w, r, z, G, L, J, H, b), QQ)
    variables = names.copy()
    rows = {f"{index}{p}{q}{t}": [scalars.from_expr(x) for x in row] for (p, q, t, index), row in zip(
        ((p, q, t, index) for p in (1, 2) for q in (1, 2)
         for t in (1, 2) for index in range(1, 5)), odd.tolist(), strict=True)}
    # Solve only with the indicated units. Substitution in every remaining
    # row proves sharpness over the whole parameter ring.
    groups = [
        ("2111 4111 1211 2211", "Z121 Z112 Y211 T121", [G, -h[1, 0], -L, u-n]),
        ("4211 4212 4222 1111", "Y121 Z212 Z222 T111", [o-v, -H, -H, j[0, 0]]),
        ("4112 2122 2112 4121", "Y112 T212 Z122 X121", [v-o, n-u, G, i[0, 0]]),
        ("3122 1112 2212 1122", "T211 T221 X212 T222", [-k[0, 1], J, -f[0, 0], J]),
        ("3222 4221 3112 3212", "Y221 X112 X122 X222", [-G*z/n, H*L*n/(G*a), -w, -w]),
        ("4122 1221 2121 1121", "Y212 Z221 T112 T122", [v-o, c-a, n-u, J]),
    ]
    for indices, columns, pivots in groups:
        for key, col, unit in zip(indices.split(), columns.split(), pivots, strict=True):
            variables.remove(col)
            jcol = names.index(col)
            row = rows.pop(key)
            pivot = row[jcol]
            assert pivot and pivot == scalars.from_expr(unit)
            for label, eq in rows.items():
                if eq[jcol]:
                    scale = eq[jcol] / pivot
                    rows[label] = [x - scale*y if y else x
                                   for x, y in zip(eq, row, strict=True)]
    assert all(not any(row) for row in rows.values())
    assert set(variables) == set("X111 X211 X221 Y111 Y122 Y222 Z111 Z211".split())
    assert odd[:, [names.index("Z111"), names.index("Z211")]].is_zero_matrix
    print("PASS: 24 unit pivots, eight free coordinates and projection rank six")


def verify():
    A, C, D = diag(2, 1), diag(2, 1), diag(3, 1)
    B = Matrix([[2, 1], [1, 3]])
    S, R = B + diag(Rational(5, 3), 0), C * D
    g = Matrix([[0, 1], [0, 0]])
    h = Matrix([[0, 0], [Rational(3, 2), 2]])
    j = Matrix([[Rational(2, 3), 1], [0, 0]])
    l = diag(Rational(2, 3), 0)
    m, i = -C.inv() * g * B, -A.inv() * j * D
    f, k = -C.T * l.T * A.inv(), -D.inv() * h.T * B.T
    assert S.det() == (A * B).det() and B[0, 1] * B[1, 0] != 0
    assert odd_rank(A, B, C, D, R, S, g, h, i, j, k, l, f, m) == 24
    print("PASS: adjacent triangles, odd rank 24 over Q")


if __name__ == "__main__":
    verify()
    verify_family()
