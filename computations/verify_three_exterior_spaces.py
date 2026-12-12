"""Three 15-spaces at the Walsh certificate, over F_53, using python-flint 0.9.0."""
from itertools import combinations, combinations_with_replacement, product
from flint import nmod_mat
from verify_walsh_full_component import P, K, matrices, point_certificate, vector

S = list(combinations_with_replacement(K, 2))
T = list(combinations(K, 2))
X = range(20)


def kernel(a):
    m, n = a.nullspace()
    return nmod_mat([[int(m[i, j]) for j in range(n)] for i in range(a.ncols())], P)


def one(a):
    b = kernel(a)
    assert b.ncols() == 1
    return vector([int(i) for i in b.entries()])


def horizontal(*matrices):
    return nmod_mat([sum(rows, []) for rows in zip(*(m.tolist() for m in matrices))], P)


def coordinates():
    first, second = matrices()
    point_certificate(first, second)
    seed = (1, 3, 10, 2)
    points = {tuple(int(i == j) for i in K) for j in K}
    points.update(vector([(-1)**((c & i).bit_count()) * seed[i ^ x] for i in K])
                  for x, c in product(K, repeat=2))
    triples = []
    basis, n = first.transpose().rref()
    assert n == 6
    for a in sorted(points):
        b = one(nmod_mat([[sum(a[i]*basis[j, 4*i+k] for i in K) for k in K]
                          for j in range(6)], P))
        # second has rows (k,j), columns (i,l), so contraction with b leaves k.
        c = one(nmod_mat([[sum(b[j]*second[4*k+j, z] for j in K)
                           for k in K] for z in range(16)], P))
        triples.append((a, b, c))
    return tuple(zip(*triples))


def edge(l, v):
    a = [[x[i]*y[j] % P for i, j in product(K, repeat=2)] for x, y in zip(l, v)]
    assert nmod_mat(a, P).rank() == 10
    weights = one(nmod_mat([[row[i]*row[j] for row in a]
                            for i, j in combinations_with_replacement(range(16), 2)], P))
    assert all(weights)
    # Use Q=(V^2)^perp for the ordinary dot product, absorbing the trace weights.
    q = nmod_mat([[z*x[i]*x[j] % P for i, j in S] for x, z in zip(l, weights)], P)
    wedge = nmod_mat([[(l[p][i]*l[r][j]+l[p][j]*l[r][i]) *
                       (v[p][b]*v[r][d]-v[p][d]*v[r][b]) % P
                       for (i, j), (b, d) in product(S, T)] for p, r in combinations(X, 2)], P)
    assert wedge.rank() == 45
    # Symmetric tensors in wedge are sums, so the diagonal evaluation is twice q.
    return q, kernel(wedge)


def check_cross(u, v, w):
    # The orthogonal complement uses the ordinary dot product on the split algebra.
    opposite = nmod_mat([[a[i]*c[k] for i, k in product(K, repeat=2)]
                         for a, c in zip(u, w)], P)
    s = kernel(opposite.transpose())
    assert s.ncols() == 4
    assert nmod_mat([[s[p, i]*v[p][j] for i, j in product(K, repeat=2)]
                     for p in X], P).rank() == 16
    # Direct rank of psi in W tensor D, keeping all sixteen generators of UV.
    r = kernel(nmod_mat([[b[j]*c[k] for j, k in product(K, repeat=2)]
                         for b, c in zip(v, w)], P))
    assert r.ncols() == 6
    psi = nmod_mat([[sum(v[p][j]*r[4*j+k, h] for j in K)*u[p][i]*v[p][a]
                     for h, i, a in product(range(6), K, K)] for p, k in product(X, K)], P)
    assert psi.rank() == 44
    print("PASS F_53: UW 16, VS 16, mixed edge rank 44")


def main():
    u, v, w = coordinates()
    check_cross(u, v, w)
    triple = nmod_mat([[a[i]*b[j]*c[k] % P for i, j, k in product(K, repeat=3)]
                       for a, b, c in zip(u, v, w)], P)
    assert triple.rank() == 20
    q, left = edge(u, v)
    r, right = edge(w, v)
    assert q.rank() == r.rank() == horizontal(q, r).rank() == 10
    piv = q.transpose().rref()[0].tolist()
    rows = [next(i for i, a in enumerate(row) if a) for row in piv]
    def minor(m):
        return nmod_mat([m.tolist()[i] for i in rows], P)
    change = minor(q).inv()*minor(r)
    assert q*change == r
    lift = nmod_mat([[change[i, j]*int(t == s) for j, s in product(range(10), T)]
                     for i, t in product(range(10), T)], P)
    right = lift * right
    mu = nmod_mat([[q[p, i]*((b == k)*v[p][d]-(d == k)*v[p][b])
                    for i, (b, d) in product(range(10), T)] for p, k in product(X, K)], P)
    central = kernel(mu)
    assert mu.rank() == 45
    assert all(horizontal(a, b).rank() == 30
               for a, b in combinations((left, right, central), 2))
    assert horizontal(left, right, central).rank() == 45
    print("PASS F_53: triple 20, three kernels 15, pair sums 30, total 45")


if __name__ == '__main__':
    main()
