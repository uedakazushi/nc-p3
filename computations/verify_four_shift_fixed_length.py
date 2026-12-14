"""Fixed-length formulas: universal comparison maps, local examples and sharpness."""
from itertools import combinations, product

import sympy as s


def universal():
    n = s.Matrix(s.symbols('n:3'))
    m = s.Matrix(s.symbols('m:3'))
    P = s.Matrix(3, 3, s.symbols('p:9'))
    lam, mu = s.symbols('l h')
    q = n.cross(m).T*P
    z = P.adjugate()*(lam*m-mu*n)
    assert s.expand((q*z)[0]) == 0
    for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        c = P[:, i].cross(P[:, j])
        diff = q[i]*P[:, j]-q[j]*P[:, i]-n*m.dot(c)+m*n.dot(c)
        assert all(s.expand(v) == 0 for v in diff)
        assert s.expand(z[k]-c.dot(lam*m-mu*n)) == 0
    P = P[:2, :]
    u, v = s.symbols('u v')
    q = s.Matrix([[u, v]])*P
    z = P[0, :].T.cross(P[1, :].T)
    assert s.expand((q*z)[0]) == 0
    B = s.Matrix.hstack(s.Matrix([-v, u]), P)
    assert all(s.expand(B[:, [0, i+1]].det()+q[i]) == 0 for i in range(3))
    print('PASS: both polynomial comparison maps over ZZ')


def length(polys, variables):
    G = s.groebner(polys, *variables, domain=s.QQ)
    powers = [f.LM(order=G.order).exponents for f in G.polys]
    limits = [min(v[i] for v in powers if v[i] == sum(v)) for i in range(len(variables))]
    return sum(not any(all(a >= b for a, b in zip(mon, v)) for v in powers)
               for mon in product(*map(range, limits)))


def local():
    x, y, z = s.symbols('x y z')
    for A, B in [([x, y], [x, y]), ([x, y**2], [x**2, y]), ([x, y**2], [x, y**2])]:
        e, c, t = [length(J, (x, y)) for J in [A, B, A+B]]
        assert length([a*b for a in A for b in B], (x, y)) == e+c+t
    # This 2 by 4 matrix has a noncyclic cokernel and a colength-four minors ideal.
    M = s.Matrix([[x, y, z, 0], [0, x, y, z]])
    assert length([M[:, pair].det() for pair in combinations(range(4), 2)], (x, y, z)) == 4
    # The cokernel has graded dimensions 2,2,0. All higher degrees vanish by generation.
    for degree, expected in [(1, 2), (2, 0)]:
        mons = sorted(s.itermonomials([x, y, z], degree, degree), key=str)
        rows = []
        for f, i in product(s.itermonomials([x, y, z], degree-1, degree-1), range(4)):
            rows.append([s.Poly(g*f, x, y, z).coeff_monomial(m) for g in M[:, i] for m in mons])
        assert 2*len(mons)-s.Matrix(rows).rank() == expected
    print('PASS: QQ module lengths and overlap terms (local models only)')


def sharp():
    w = s.Symbol('w')
    t, x, y, z = range(4)
    V = list(product(range(4), repeat=2))
    terms = dict.fromkeys(product(range(4), repeat=4), 0)
    relations = []
    for a, b, c in [(x, y, z), (y, z, x), (z, x, y)]:
        for word, scalar in [((t, a, b, c), 1), ((t, a, c, b), -w)]:
            for j in range(4):
                terms[word[j:]+word[:j]] += (-1)**j*scalar
        terms[t, a, t, a] -= 1-w
        terms[a, t, a, t] += 1-w
        for row in [{(b, c): 1, (c, b): -w, (t, a): w-1}, {(t, a): 1, (a, t): -1}]:
            relations.append([row.get(i, 0) for i in V])
    assert all(s.expand(value+terms[word[1:]+word[:1]]) == 0 for word, value in terms.items())
    K = s.QQ.alg_field_from_poly(s.Poly(w*w+w+1, w))
    def rank(rows):
        return s.polys.matrices.DomainMatrix(
            [[K.from_sympy(s.sympify(e).subs(w, K.ext)) for e in row] for row in rows], (len(rows), 16), K).rank()
    flat = [[terms[a+b] for b in V] for a in V]
    assert rank(relations) == rank(flat) == rank(relations+flat) == 6
    a, b, c, d = s.symbols('a b c d')
    F = s.Matrix([c*d-a*b, d*b-a*c, b*c-a*d])
    pts = list(s.eye(4).columnspace())
    pts.extend(s.Matrix([1, i, j, i*j]) for i, j in product([-1, 1], repeat=2))
    for point in pts:
        subs = dict(zip([a, b, c, d], point))
        assert F.subs(subs).is_zero_matrix and F.jacobian([a, b, c, d]).subs(subs).rank() == 3
    print('PASS: Q(zeta3) anti-cyclic tensor, six relations and eight reduced points')


if __name__ == '__main__':
    assert __debug__
    universal()
    local()
    sharp()
