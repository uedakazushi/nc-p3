"""Plane jets, the orthogonal pencil and minimum third ranks, over Q."""

from itertools import combinations
from sympy.matrices.normalforms import smith_normal_form
from verify_long_site_obstructions import L, T, d
from verify_long_site_orthogonal import (
    ms,
    inputs,
    solve,
    parts,
    groups,
    columns,
    s,
)


def coordinates():
    a, forms, Y, coord = inputs()
    sol = solve(ms)[0]
    b = ms[2:] + ms[:2]
    edge = [b[i].dot(L[i] * b[(i + 1) % 4]).subs(sol).expand() for i in range(4)]
    middle = [b[i - 1].dot(T[i] * b[(i + 1) % 4]).subs(sol).expand() for i in range(4)]
    assert [edge[3], *middle] == [coord[i] for i in parts[0]]
    k, l, h, u, v = s.symbols("k l h u v")
    n = [k, l, h, u, v]
    sub = dict(zip([a[i] for i in parts[0]], [h, k + u, l + v, u, v]))
    assert all(c.is_Symbol for c in [coord[i] for i in parts[0]])
    direct = dict(zip([coord[i] for i in parts[0]], [h, k + u, l + v, u, v]))
    assert [t.xreplace(direct).expand() for t in edge] == [h - l, h + k - l, h + k, h]
    assert (
        sum(d).subs(sol) - coord[1] + coord[2] - coord[5] - 2 * coord[8]
    ).expand() == 0
    S = s.Matrix([[u, h + k], [h + k, v]])
    Z = s.Matrix([[a[4], -a[6]], [a[2], -a[5]]])
    eq = Z * s.Matrix([k, k + l]) - S * s.Matrix([2 * a[8], 2 * a[11]])
    F = forms.xreplace(sub).subs(a[1], a[2] - a[5] - 2 * a[8])
    assert (F - s.Matrix([eq[0], -eq[1], eq[1] - eq[0]])).expand().is_zero_matrix
    N = Y.xreplace(sub).xreplace(
        dict.fromkeys([a[i] for part in parts[1:] for i in part], 0)
    )
    print("PASS edge, middle, return and incidence coordinates")
    return n, N


def outer(n, N):
    k, l, h, u, v = n
    B = [N.extract(groups[i], columns[i]) for i in range(3)]
    assert (
        B[1].to_DM().det().as_expr()
        + 16 * k**2 * l**2 * h * (h + k) * (h - l) * (h + k - l)
    ).expand() == 0
    for sub in [{h: 0, l: k}, {k: -h, l: h}]:
        assert B[1].xreplace(sub).to_DM().rank() == 6
    for M in [B[0], B[2]]:
        assert M.to_DM().rank() == 3
        minors = [
            M.extract(I, J).det()
            for I in combinations(range(M.rows), 3)
            for J in combinations(range(M.cols), 3)
        ]
        c = s.symbols(f"c:{len(minors)}")
        poly = s.Poly(sum(x * y for x, y in zip(c, minors)) - k * k * l, *n)
        assert s.linsolve(poly.coeffs(), c) != s.EmptySet
    for r in [k, l]:
        assert [M.subs(r, 0).to_DM().rank() for M in B] == [2, 6, 2]
    print("PASS determinant and opposite double zeros")


def exceptional(n, N):
    t = s.Symbol("t")
    for vec, powers in [
        ([0, 1, 0, 0, t], []),
        ([0, 1, 1, 0, t], []),
        ([1, 0, 0, t, 0], []),
        ([1, 0, -1, t, 0], []),
        ([0, 0, 1, t, 0], [1, 1]),
        ([0, 0, 1, 0, t], [1, 1]),
        ([0, 0, t, 1, 2 * t**2], [2, 2]),
    ]:
        M = N.xreplace(dict(zip(n, vec)))
        diag = smith_normal_form(M, domain=s.QQ.poly_ring(t)).diagonal()
        assert sum(x != 0 for x in diag) == 8
        assert [s.Poly(x, t).monic().as_expr() for x in diag if x.free_symbols] == [
            t**i for i in powers
        ]
    for v in s.eye(5).tolist()[2:]:
        assert N.xreplace(dict(zip(n, v))).rank() == 6
    print("PASS six lines, conic and three coordinate axes")


if __name__ == "__main__":
    n, N = coordinates()
    outer(n, N)
    exceptional(n, N)
