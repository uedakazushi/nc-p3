"""The four cyclic charts at the same two-conic pencil, over Q(i)."""
from itertools import product, combinations
import sympy as s

i = s.I
letters = 'apqd'
words = [''.join(q) for q in product(letters, repeat=4)]
pairs = [q[:2] for q in words[::16]]


def rot(w, j):
    return w[j:] + w[:j]


def relations(k, eta):
    def x(q):
        return s.eye(16)[pairs.index(q), :]
    u = x('pa') + eta*x('aq')
    v = x('qa') + eta*x('ap')
    return s.Matrix.vstack(
        x('aa') - k*eta**2*x('dd'), u-v,
        k*eta**2*x('ad') + x('da') + eta*x('pq'),
        eta**2*x('ad') + k*x('da') + eta*x('qp'),
        k*eta**2*x('pd') + eta*x('dq'),
        eta**2*x('qd') + k*eta*x('dp'))


def finite(r):
    a = s.symbols('a p q d')
    ev = s.Matrix.vstack(*(s.Matrix([a])*r.row(j).reshape(4, 4) for j in range(6)))
    minors = [s.expand(ev[list(j), :].det()) for j in combinations(range(6), 4)]
    for x in a:
        g = s.groebner(minors+[x-1], *a, order='grevlex', extension=i)
        assert g.is_zero_dimensional or list(g) == [1]


def orbit(word, lam):
    v = {}
    for j in range(4):
        key = rot(word, j)
        v[key] = v.get(key, 0) + lam**j
    return s.Matrix(16, 16, [v.get(w, 0) for w in words])


def columns(mats):
    return s.Matrix.hstack(*(v.reshape(v.rows*v.cols, 1) for v in mats))


def chart(eta):
    r = relations(i, eta)
    assert r.rank() == 6
    n = s.Matrix.hstack(*r.nullspace())
    lam = -1/eta
    basis = [orbit(w, lam) for w in words if all(w <= rot(w, j) for j in range(1, 4))]
    basis = [m for m in basis if not m.is_zero_matrix]
    assert len(basis) == len(s.Matrix.hstack(*[m.reshape(256,1) for m in basis]).columnspace())
    kernel = columns([m*n for m in basis]).nullspace()
    assert len(kernel) == 1
    top = sum((u*m for u, m in zip(kernel[0], basis)), s.zeros(16))
    assert top.rank() == 6 and top[0, 1] != 0
    top = top / top[0, 1]
    weights = dict(a=0, p=1, q=1, d=2)

    def degree(q):
        return sum(weights[c] for c in q) % 4

    assert all(degree(q) == 1 for q, v in zip(words, top) if v)
    groups = [[], [], [], []]
    for m in basis:
        key = next(q for q, v in zip(words, m) if v)
        groups[degree(key)].append(n.T*m*n)
    dims = [len(g) for g in groups]
    nullities = [len(g) - columns(g).rank() for g in groups]
    expected = {1: ([18, 16, 16, 16], [5, 7, 6, 6]),
                -1: ([22, 16, 16, 16], [6, 7, 5, 6]),
                i: ([16, 16, 12, 16], [5, 7, 4, 4])}
    assert (dims, nullities) == expected[i if eta == -i else eta]
    print(eta, dims, nullities)
    return top


def opposite(m):
    return s.Matrix(16, 16, lambda a, b: m[4*(a//4)+b//4, 4*(a%4)+b%4])


def transverse(w):
    t = s.Symbol("t")
    data = dict(aaap=1, aaaq=-1, apdd=-i, aqdd=i, adpd=i, adqd=i,
                addp=i, addq=-i, dpqp=-1, dqpq=-i)
    assert w == sum((v*orbit(q, i) for q, v in data.items()), s.zeros(16))
    direction = orbit("aqpd", i) + orbit("adqp", i) - orbit("apdq", i)
    m = w + t*direction
    a = opposite(w)
    nd = s.Matrix.hstack(*a.T.nullspace()).T*opposite(direction)*s.Matrix.hstack(*a.nullspace())
    assert a.rank() == 8 and nd.rank() == 4
    for mat, idx, det in [(m, [0, 1, 2, 3, 7, 9], t**4),
                          (opposite(m), [0, 1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13], -t**10)]:
        assert s.expand(mat[idx, idx].det() - det) == 0
        assert mat.to_DM().rank() == len(idx)


if __name__ == '__main__':
    finite(relations(i, i))
    charts = {eta: chart(s.sympify(eta)) for eta in [1, -1, i, -i]}
    transverse(charts[i])
    print('PASS: finite point graph, four tangent tables and transverse rank jump.')
