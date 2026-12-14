"""Exact middle-degree gluing certificates over QQ for equal normal cuts.

The caller supplies a standard finite Frobenius candidate and a normal cut.
Use four path positions also for the two-period example, repeating both rows.
The prescribed profile is a cheap preliminary rejection test.
"""
from math import comb

from finite_rank_recognition import I, ONE, Paths, add, fmpq_mat, product, reduction, sparse, sp
from verify_twenty_point_companion import gram_half, flip, tensor, J


def third_space(edges, p):
    """W_3 in R_p tensor V, using the 24 coordinates of the first inclusion."""
    def columns(start):
        return sp.Matrix(16, 6, lambda i, j: edges[start % 4][j].get(i, 0))
    a = sp.kronecker_product(columns(p), sp.eye(4))
    b = sp.kronecker_product(sp.eye(4), columns(p+1))
    basis = a.row_join(-b).nullspace()
    assert len(basis) == 4
    return [sparse(v[:24, :]) for v in basis]


def low_third(edges, left, m):
    # An injective d_4 follows from absence of low left socle.
    for p in I:
        w = third_space(edges, p)
        ranks = []
        for j in range(m):
            end = (p+3+j) % 4
            dims = [len(v) for v in left.bases[-end % 4]]
            steps = left.steps[-end % 4][j+1]
            mat = fmpq_mat(6*dims[j+1], 4*dims[j])
            for h, column in enumerate(w):
                for key, c in column.items():
                    a, letter = divmod(key, 4)
                    for x in range(dims[j]):
                        for y, val in steps[4*x+letter].items():
                            mat[a*dims[j+1]+y, h*dims[j]+x] += c*val
            rank = mat.rank()
            if rank != 4*dims[j]-(dims[j-1] if j else 0):
                return False
            ranks.append(rank)
        if not p:
            print("Third differential:", ranks, flush=True)
    return True


def glue(right, left, p, m):
    """F(xa,y) = G(x,ay). Eliminate G using the chosen left word basis."""
    end = -(p+2*m) % 4
    a = len(right.bases[p][m])
    b = len(right.bases[p][m+1])
    if a != len(left.bases[end][m]) or b != len(left.bases[end][m-1]):
        return False
    r, l = right.steps[p][m+1], left.steps[end][m]
    positions = {word: h for h, word in enumerate(left.bases[end][m-1])}
    pivots = [4*positions[word[:-1]]+word[-1] for word in left.bases[end][m]]
    if any(l[q] != {i: ONE} for i, q in enumerate(pivots)):
        raise ValueError("not a quotient word basis")

    def entry(i, q):
        y, letter = divmod(q, 4)
        return {b*z+y: c for z, c in r[4*i+letter].items()}

    def equations():
        rest = sorted(set(l)-set(pivots))
        for i in range(a):
            row = [entry(i, q) for q in pivots]
            for q in rest:
                relation = entry(i, q)
                for z, c in l[q].items():
                    add(relation, row[z], -c)
                yield relation

    free, proj = reduction(equations(), b*b)
    if len(free) != 1:
        return False
    f = [proj[i].get(0, 0) for i in range(b*b)]
    if fmpq_mat(b, b, f).rank() != b:
        return False
    g = fmpq_mat(a, a, [sum(c*f[z] for z, c in entry(i, q).items())
                        for i in range(a) for q in pivots])
    return g.rank() == a


def middle(edges, d, squares=None, quartics=None):
    m = 2*d-2
    assert (d == 2 and squares is not None and quartics is None) or (
        d == 4 and squares is None and quartics is not None)
    relations = edges if squares is None else [r+squares for r in edges]
    opposite = [[{4*(k % 4)+k//4: v for k, v in row.items()}
                 for row in relations[(-p-2) % 4]] for p in I]
    back = None if quartics is None else [
        [{word[::-1]: v for word, v in row.items()} for row in quartics[-p % 4]]
        for p in I]
    right, left = Paths(relations, quartics), Paths(opposite, back)
    for j in range(1, m+2):
        size = sum(sum(v) == j for v in product(range(d), repeat=4))
        if not right.check(j, size) or (j <= m and not left.check(j, size)):
            return False
    return (right.top_socle(m) and left.top_socle(m) and low_third(edges, left, m)
            and all(glue(right, left, p, m) for p in I))


def main():
    b = gram_half(1)
    raw = [b, b[:, flip]*tensor(sp.eye(4), J)]
    edges = [[sparse(r.row(i)) for i in range(6)] for r in raw]*2
    assert middle(edges, 2, squares=[{5*i: ONE} for i in I])
    print("Two-period square cut, through length three.", flush=True)
    edges = [[{4*j+i: ONE, 4*i+j: -2*ONE} for i in I for j in range(i+1, 4)] for p in I]
    quartics = [[{(i,)*4: ONE} for i in I] for p in I]
    assert middle(edges, 4, quartics=quartics)
    assert not middle(edges, 4, quartics=[q[:-1]+[q[0]] for q in quartics])
    print("Noncentral quantum fourth powers through length seven and infinite control.")


if __name__ == '__main__':
    main()
