"""Rank of the partial transpose on the pencil annihilator, over QQ (SymPy)."""
import sympy as sp


def right(n):
    return sp.eye(n).row_join(sp.zeros(n, 1)), sp.zeros(n, 1).row_join(sp.eye(n))


def pencil(e, f, regular):
    blocks = [right(i) for i in e] + [tuple(v.T for v in right(i)) for i in f]
    for i, root in regular:
        identity = sp.eye(i)
        jordan = root*identity + identity[:, 1:].row_join(sp.zeros(i, 1))
        blocks.append((identity, jordan))
    return tuple(sp.diag(*b) for b in zip(*blocks))


def verify(e, f, regular, rank):
    r, s = pencil(e, f, regular)
    assert r.shape == s.shape == (4, 4)
    H = sp.Matrix.hstack(*sp.Matrix([list(r), list(s)]).nullspace())
    B = sp.Matrix(16, 16, lambda i, j: r[i//4, j%4]*s[j//4, i%4]
                  - s[i//4, j%4]*r[j//4, i%4])
    assert B == -B.T and H.cols == 14
    assert (H.T*B*H).rank() == rank
    if e == f == (1,):
        for j in (4, 7):
            vec = sp.eye(16)[:, j]
            assert (H.row_join(vec)).rank() == 14 and H.T*B*vec == sp.zeros(14, 1)
    if e == f == (0, 1):
        a, b = H[3, :], H[13, :]-H[10, :]
        assert H.T*B*H == a.T*b-b.T*a
    print(e, f, regular, rank)


for i, j, blocks, rank in [
    (0, 0, [(3, 0)], 4),
    (0, 0, [(1, 0), (2, 1)], 6),
    (0, 0, [(1, 0), (1, 1), (1, 2)], 6),
    (0, 1, [(1, 0), (1, 1)], 8),
    (0, 1, [(2, 0)], 6),
    (0, 2, [(1, 0)], 8),
    (0, 3, [], 10),
    (1, 1, [(1, 0)], 8),
    (1, 2, [], 10),
]:
    verify((i,), (j,), blocks, rank)
verify((0, 0), (0, 2), [], 4)
verify((0, 0), (1, 1), [], 6)
verify((0, 1), (0, 1), [], 2)
print("PASS")
