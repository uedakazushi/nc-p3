"""Geometric S4 and S18 certificates. No random search or machine-integer arrays."""
from itertools import combinations, combinations_with_replacement, permutations, product

from flint import nmod_mat, nmod_poly


def equations(blocks, values):
    """All commutators, split by number of normal indices, without traces."""
    p = blocks[0][0].modulus()
    letters = []
    for n, (a, b, c) in enumerate(blocks):
        start = 8 * n
        letters.append([nmod_mat([[0, 0, 0], [0, a[0, 0], a[0, 1]],
                                  [0, a[1, 0], a[1, 1]]], p)])
        for i in range(2):
            s = start + 4 * i
            letters[-1].append(nmod_mat([[0, b[i, 0], b[i, 1]],
                                          [c[0, i], *values[s:s+2]],
                                          [c[1, i], *values[s+2:s+4]]], p))
    G, Q, F, P = letters
    gf = {(i, j): G[i]*F[j]-F[j]*G[i] for i, j in product(range(3), repeat=2)}
    qp = {(i, j): Q[i]*P[j]-P[j]*Q[i] for i, j in product(range(3), repeat=2)}
    rows = [[] for _ in range(5)]
    for a, b, c, d in product(range(3), repeat=4):
        rows[sum(i != 0 for i in (a, b, c, d))].append(
            int(gf[a, c][b, d] + qp[b, d][a, c]))
    assert not any(rows[0]+rows[1]+rows[2])
    return rows[3], rows[4], letters


def odd(blocks):
    p = blocks[0][0].modulus()
    return nmod_mat([equations(blocks, [int(i == j) for j in range(32)])[0]
                     for i in range(32)], p).transpose()


def interpolate(xs, ys, p):
    result, basis = nmod_poly([], p), nmod_poly([1], p)
    for a, b in zip(xs, ys, strict=True):
        result += basis * ((b-int(result(a))) * pow(int(basis(a)), -1, p) % p)
        basis *= nmod_poly([-a, 1], p)
    return result


def pencil(p, data, at=None):
    A, B, C, D, u, E = [nmod_mat(2, 2, row, p) for row in data]
    I = nmod_mat([[1, 0], [0, 1]], p)
    J = C*D*(D*C).inv() - u*A*B*(B*A).inv()*u.inv()
    assert J[0, 0] and E.det() and (E*J)[0, 0]+(E*J)[1, 1] == 0
    F = u.inv()*E*u
    ep = E*C*D*(D*C).inv()
    fp = (F*A*B).transpose()*(A.transpose()*B.transpose()).inv()
    v = u.inv()*(I-E)
    assert ep[1, 0] and fp[1, 0]
    xs, ys = [], []
    selected = None
    for x in range(30):
        r = nmod_mat([[1, x], [0, 0]], p)
        h = ep*r+r*fp-r*int(ep[0, 0]+ep[1, 1])
        assert ep*h == h*fp
        if not h.det():
            continue
        l = h.inv()*(I-ep)
        blocks = [(A, u*A, (h*A.transpose()).transpose()),
                  (C, v*C, -D.inv()*h*A.transpose()*B.transpose()),
                  (B, (-A.transpose().inv()*l*D*C).transpose(), -A.inv()*v*C*D),
                  (D, l*D, -C.inv()*u*A*B)]
        xs.append(x)
        ys.append(int(odd(blocks).det())*pow(int(h.det()), 8, p) % p)
        if x == at:
            selected = blocks
        if len(xs) >= 17 and (at is None or selected is not None):
            break
    assert len(xs) >= 17
    det = interpolate(xs, ys, p)
    assert det.degree() == 16
    scalar, factors = det.factor()
    q = nmod_poly([1], p)
    for f, m in factors:
        assert m == 4
        q *= f
    assert q**4*int(scalar) == det and q.gcd(q.derivative()).degree() == 0
    print(p, 'quartic', q, 'degrees', sorted(f.degree() for f, _ in factors))
    return q, sorted(f.degree() for f, _ in factors), selected


def quadrics(blocks):
    p = 53
    M = odd(blocks)
    basis, d = M.nullspace()
    assert d == 4
    H = nmod_mat([row[:4] for row in basis.tolist()], p)
    assert H.tolist()[-4:] == [[int(i == j) for j in range(4)] for i in range(4)]
    assert H.rank() == 4 and (M*H).rank() == 0

    def solve(z):
        vals = (H*nmod_mat(4, 1, z, p)).entries()
        a, b, letters = equations(blocks, vals)
        assert not any(a)
        return b, letters

    constant = solve([0]*4)[0]
    squares = [[x-y for x, y in zip(solve([int(i == j) for j in range(4)])[0], constant)]
               for i in range(4)]
    mixed = []
    for i, j in combinations(range(4), 2):
        vals = solve([int(k in (i, j)) for k in range(4)])[0]
        mixed.append([x-c-a-b for x, c, a, b in zip(vals, constant, squares[i], squares[j])])
    rows, rank = nmod_mat([constant, *squares, *mixed], p).transpose().rref()
    assert rank == 2
    hess = []
    for row in rows.tolist()[:2]:
        mat = nmod_mat(5, 5, p)
        for i, x in enumerate(row[:5]):
            mat[i, i] = 2*x
        for (i, j), x in zip(combinations(range(1, 5), 2), row[5:], strict=True):
            mat[i, j] = mat[j, i] = x
        hess.append(mat)
    return hess, solve


def edge(letters):
    """Fifteen quartic minors and multiplication by two linear forms."""
    p, indices = 53, range(4)
    G, Q, _, _ = letters
    # Six equations as 4 by 4 matrices, columns indexed by the second point.
    matrices = []
    for side in range(2):
        for i in range(3):
            r = nmod_mat(4, 4, p)
            if side:
                r[i+1, 0] = 1
            else:
                r[0, i+1] = 1
            for a, b in product(range(3), repeat=2):
                r[a+1, b+1] = Q[b][a, i] if side else G[a][b, i]
            matrices.append(r)
    quartic = {t: j for j, t in enumerate(combinations_with_replacement(indices, 4))}

    def linear(l):
        rows = []
        for t in combinations_with_replacement(indices, 3):
            row = [0]*35
            for i in indices:
                row[quartic[tuple(sorted((*t, i)))]] += l[i]
            rows.append(row)
        return rows

    rows = linear([1]*4)
    for selected in combinations(matrices, 4):
        row = [0]*35
        for perm in permutations(indices):
            sign = (-1)**sum(i > j for i, j in combinations(perm, 2))
            for t in product(indices, repeat=4):
                value = sign
                for j in indices:
                    value *= int(selected[j][t[j], perm[j]])
                row[quartic[tuple(sorted(t))]] += value
        rows.append(row)
    coeff = nmod_mat(linear(indices), p)*nmod_mat(rows, p).inv()
    return nmod_mat([r[:20] for r in coeff.tolist()], p).charpoly()


def verify():
    p = 1009
    fixed = [[704, 943, 625, 548], [834, 111, 470, 864], [744, 385, 985, 958],
             [640, 389, 949, 586], [115, 928, 51, 8]]
    for t, expected in [(2, [4]), (5, [1, 3])]:
        E = [(a+t*b) % p for a, b in zip([178, 981, 792, 235], [956, 80, 875, 847])]
        q, degrees, _ = pencil(p, [*fixed, E])
        assert degrees == expected
        assert q == nmod_poly([300, 1003, 979, 232, 1] if t == 2 else
                              [527, 307, 660, 725, 1], p)

    p = 53
    q, _, blocks = pencil(p, [[47, 22, 7, 41], [51, 52, 49, 19], [38, 51, 30, 49],
                              [31, 9, 24, 32], [16, 37, 21, 49], [24, 35, 4, 7]], 24)
    assert q == nmod_poly([34, 17, 6, 44, 1], p)
    assert not q(24) and q.derivative()(24)
    (a, b), solve = quadrics(blocks)
    assert a.rank() == 5 and b.rank() == 4
    disc = interpolate(range(6), [int((a+b*x).det()) for x in range(6)], p)
    assert disc == (nmod_poly([4, 1], p)*nmod_poly([5, 1], p)
                    * nmod_poly([51, 42, 1], p)*29)
    assert disc.gcd(disc.derivative()).degree() == 0
    print('Hessian determinant', disc.factor())
    # All 4-minors cannot vanish simultaneously, including over extension fields.
    common = disc
    for ix in combinations(range(5), 4):
        minor = interpolate(range(5), [int(nmod_mat(
            [[(a+b*x)[i, j] for j in ix] for i in ix], p).det()) for x in range(5)], p)
        common = common.gcd(minor)
    assert common.degree() == 0
    for z, expected in [([27, 26, 46, 14], [1, 2, 3, 3, 9]),
                        ([47, 49, 7, 2], [1, 17]), ([19, 11, 26, 11], [18])]:
        vals, letters = solve(z)
        assert not any(vals)
        y = nmod_mat(5, 1, [1, *z], p)
        assert nmod_mat([(r*y).entries()[1:] for r in (a, b)], p).rank() == 2
        f = edge(letters)
        assert f.degree() == 20 and not f(0) and not f(1)
        assert f.gcd(f.derivative()).degree() == 0
        degrees = sorted(g.degree() for g, _ in f.factor()[1])
        assert degrees == [1, 1, *expected]
        print(p, z, 'residual degrees', degrees[2:])
    print('PASS: S4 on quartic roots and S18 on residual marks')


if __name__ == '__main__':
    assert __debug__
    verify()
