"""Second flattening and last support of the square-root differential over QQ."""
from itertools import combinations, combinations_with_replacement, product
from finite_rank_recognition import I, axis_form, sp
from verify_finite_axis_forms import binary, companion, edge
from verify_finite_rank_recognition import nodal, binary_sample


def check(w, rank):
    form = axis_form(w)
    assert form.T == -form and form.to_DM().rank() == rank
    blocks = [form[4*i:4*i+4, 4*j:4*j+4] for i, j in combinations(I, 2)]
    assert all(b == b.T for b in blocks)
    six = sp.Matrix.hstack(*(b.reshape(16, 1) for b in blocks)).to_DM().rank()
    last = sp.Matrix.hstack(*blocks).to_DM().rank()
    assert (six, last) == (6, 3 if rank == 6 else 4)
    print("alternating, opposite, triple", rank, six, last, flush=True)


def pfaffian():
    t = sp.Symbol("t")
    u = sp.symbols("u:6")
    A = sp.zeros(4)
    for (i, j), a in zip(combinations(I, 2), u):
        A[i, j], A[j, i] = a, -a
    J = sp.diag(sp.Matrix([[0, 1], [-1, 0]]), sp.Matrix([[0, 1], [-1, 0]]))
    P = A - t*J
    pf = P[0, 1]*P[2, 3] - P[0, 2]*P[1, 3] + P[0, 3]*P[1, 2]
    assert sp.expand(pf**2-P.det()) == 0
    L = J.inv()*A
    for M in (L, sp.eye(4)):
        assert M.T*J == J*M
    assert sp.expand(L*L+pf.expand().coeff(t)*L+pf.subs(t, 0)*sp.eye(4)) == sp.zeros(4)
    # Coordinate version of the binary bracket isomorphism.
    x, y, p, q = sp.symbols("x y p q")
    F = ((x-y)*(x-p)*(x-q)*(y-p)*(y-q)).expand()
    M = sp.Matrix([[F.coeff(x, i).coeff(y, j).coeff(p, a).coeff(q, b)
                    for a, b in combinations_with_replacement(range(3), 2)]
                   for i, j in combinations(I, 2)])
    assert M.det() != 0
    print("PASS symbolic Pfaffian and binary bracket isomorphism")


if __name__ == "__main__":
    pfaffian()
    flip = [4*j+i for i, j in product(I, repeat=2)]
    for w, ranks in ((nodal(-2), (8, 8)), (binary_sample(False), (8, 6)),
                     (binary_sample(True), (6, 6))):
        check(w, ranks[0])
        check(w[flip, :], ranks[1])
    for w, ranks in (
        (binary(sp.Matrix(6, 4, [2,0,7,5, 1,2,11,2, 4,-4,2,7, 3,9,1,3, 0,7,4,1, 0,-1,0,4])), (6, 10)),
        (binary(sp.Matrix(6, 4, [2,3,0,5, 1,-4,0,2, 4,1,2,7, 3,1,1,3, 0,-9,4,0, 0,5,3,8])), (6, 8)),
        (companion(edge())[0], (10, 10)),
    ):
        check(w, ranks[0])
        check(w.T, ranks[1])
