"""Marked edge linear map over QQ(i), including a nonsimple point.

Run with SymPy 1.14. The AS and length assertions use the CI proof of
prop:cyclic-five-double-point-as, not a truncation check.
"""
from sympy import QQ_I, I, Matrix, eye, kronecker_product as kron, zeros
from verify_cyclic_five_double_point_as import relations


def rank(m):
    return m.expand().to_DM().convert_to(QQ_I).rank()


def main():
    r = relations(1)
    for j, k in enumerate([10, 0, 15, 5], start=2):
        r[j, k] = 1+I
    p, q = Matrix([[1, 1, 1, 1]]), Matrix([[I, -1, 1, -I]])
    assert (r*kron(p.T, q.T)).expand() == zeros(6, 1)
    a, b = kron(p, eye(4))*r.T, kron(eye(4), q)*r.T
    assert (rank(a), rank(b), rank(a.col_join(b))) == (3, 3, 5)
    d1, d2 = [r.T*m.to_DM().convert_to(QQ_I).nullspace().to_Matrix().T for m in (a.expand(), b.expand())]
    # v has coordinates (i,b,c), u has coordinates (b,c,j).
    left = Matrix(12, 4, lambda ib, c: d2[4*(ib % 4)+c, ib//4])
    right = Matrix(12, 4, lambda cj, b: d1[4*b+cj//3, cj % 3])
    l, m = [h.T.expand().to_DM().convert_to(QQ_I).nullspace().to_Matrix() for h in (left, right)]
    assert l.shape == m.shape == (9, 12)
    # Tensors use lexicographic order i,b,c,j throughout.
    incl = kron(eye(3), r.T, eye(3))
    u, v = d1.reshape(48, 1), d2.T.reshape(48, 1)
    shifts = kron(eye(3), u).row_join(kron(v, eye(3)))
    phi = (kron(l, m)*incl).expand()
    assert phi.shape == (81, 54) and rank(phi) == 47
    assert rank(shifts) == 6 and rank(incl.row_join(shifts)) == 54
    assert (kron(l, m)*shifts).expand() == zeros(81, 6)
    for sol in phi.to_DM().convert_to(QQ_I).nullspace().to_Matrix().T.columnspace():
        z = incl*sol
        if rank(shifts.row_join(z)) == 7:
            break
    else:
        raise AssertionError('no nonzero completion class')
    w = zeros(16)
    w[:4, :] = d1.col_insert(0, zeros(16, 1)).reshape(4, 16)
    w[4:, :] = z.reshape(48, 3).col_insert(0, v).reshape(12, 16)
    edge = Matrix(16, 16, lambda bc, ij: w[4*(ij//4)+bc//4, 4*(bc % 4)+ij % 4])
    assert rank(w) == rank(edge) == rank(edge.row_join(r.T)) == 6
    print('PASS QQ(i): tangent dimension 1, rank 47, shifts 6, both cuts 6, edge recovered')


if __name__ == '__main__':
    main()
