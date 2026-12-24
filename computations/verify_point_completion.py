"""Exact low-order checks for point completions, the plane flow and two ribbons."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from sympy import Matrix, Rational, eye, symbols


def words(d):
    return product(range(3), repeat=d)


def local_relations(n, sign=1):
    """Mixed relation X_i h - h X_(i+1) = sign**i (successor of h)**2."""
    assert sign in (-1, 1)
    z = [{(i,): 1} for i in range(3)]
    for _ in range(n - 2):
        z = [
            {(i,): 1} | {(j,) + w: a for w, a in z[j].items() if len(w) + 1 < n}
            for i, j in [(0, 1), (1, 2), (2, 0)]
        ]
    relations = []
    for i, j in combinations(range(3), 2):
        r = Counter()
        for x, y, q in [(i, j, 1), (j, i, -sign)]:
            for w, a in z[y].items():
                if len(w) + 1 < n:
                    r[(x,) + w] += q * a
        relations.append(dict(r))
    return relations


def pivots(rows):
    """First nonzero word in shortlex order, over the rationals."""
    basis = {}
    for row in rows:
        r = {w: Fraction(a) for w, a in row.items() if a}
        while r:
            p = min(r, key=lambda w: (len(w), w))
            a = r[p]
            if p not in basis:
                basis[p] = {w: b/a for w, b in r.items()}
                break
            for w, b in basis[p].items():
                u = r.get(w, 0) - a*b
                if u:
                    r[w] = u
                else:
                    r.pop(w, None)
    return basis


def graded_dimensions(n, sign):
    relations = local_relations(n, sign)
    basis = pivots(
        {u + w + v: a for w, a in row.items() if i + len(w) + j < n}
        for i in range(n-2) for j in range(n-2-i)
        for u in words(i) for v in words(j) for row in relations
    )
    cnt = Counter(map(len, basis))
    return tuple(3**i - cnt[i] for i in range(n))


def reduce_word(w, sign):
    inv = sum(i > j for i, j in combinations(w, 2))
    return tuple(sorted(w)), sign**inv


def cubic_change(sign):
    """Rank modulo coordinate changes, and the class of the cyclic correction."""
    # Columns in M for lambda, rho on monomial basis vectors of D.
    cubics = sorted({tuple(sorted(w)) for w in words(3)})
    quadrics = sorted({tuple(sorted(w)) for w in words(2)})
    left, right = (Matrix.zeros(30, 18) for _ in range(2))
    d = Matrix.zeros(18, 1)
    for i in range(3):
        d[6*i + quadrics.index(((i+1) % 3,)*2)] = 1
    for r, (i, j) in enumerate(combinations(range(3), 2)):
        for x, y, q in [(i, j, 1), (j, i, -sign)]:
            for t, w in enumerate(quadrics):
                for mat, k, z in [(left, x, w+(y,)), (right, y, (x,)+w)]:
                    m, val = reduce_word(z, sign)
                    mat[10*r+cubics.index(m), 6*k+t] += q*val
    assert (left+sign*right)*d == Matrix.zeros(30, 1)
    changes = left + right
    return changes.rank(), changes.row_join(right*d).rank()


def plane():
    """F=(y^2,z^2,x^2). Compute the bracket and restrict l(F) to l=0."""
    x, y, z, a, b, c = symbols('x y z a b c')
    v = Matrix([x, y, z])
    f = Matrix([y**2, z**2, x**2])
    beta = f.cross(v)
    assert beta.dot(f).expand() == beta.dot(v).expand() == 0
    # Basis (-b,a,0), (-c,0,a) of ker l for a != 0.
    m = Matrix([[-b, -c], [a, 0], [0, a]])
    quartic = ((m.T*Matrix.diag(c, a, b)*m).det()/a**2).cancel().expand()
    assert quartic == a**3*b + b**3*c + c**3*a
    return list(beta), quartic


def ribbon(c, d1, d2, change=None):
    """Evaluate the original six bilinear relations on two consecutive arrows.

    At [x], the pair of letters in the normalized chart is
    (t,u,y), (t,u-d1*t,c*y). Work in the ungauged relations for the products.
    """
    c = Rational(c)
    assert c != 0 and c != 1 and d1 != 0
    def cup(v, w):
        t, u, y = v
        T, U, Y = w
        U, Y = U+d1*T, Y/c
        return Matrix([t*U-u*T, y*T-t*Y, y*U-(u+d2*t)*Y])

    g = eye(3) if change is None else change
    assert g.det() and g[:2, 2].is_zero_matrix
    v, w, e = g.columnspace()
    basis = Matrix.hstack(cup(v, w)-cup(w, v), cup(e, v), cup(e, w))
    assert basis.det()
    def m(a, b):
        return basis.inv()*cup(a, b)

    assert cup(e, e).is_zero_matrix
    psi = -Matrix.hstack(m(v, e), m(w, e))[1:, :]
    # In units of A(v,w), the square is k21*x^2 - 2*k11*x*y - k12*y^2.
    a = -(m(v, w)+m(w, v))[0]
    K = Matrix([[a, -2*m(w, w)[0]], [2*m(v, v)[0], -a]])
    assert not K.is_zero_matrix and (K**2).is_zero_matrix
    recovered = 2/psi.trace()
    nil = recovered*psi-eye(2)
    ratio = 1 + next(b/k for b, k in zip(nil, K) if k)
    assert nil == (ratio-1)*K
    return recovered, ratio


if __name__ == "__main__":
    for sign in (1, -1):
        dims = graded_dimensions(6, sign)
        change = cubic_change(sign)
        assert dims == (1, 3, 6, 10, 15, 21)
        assert change[1]-change[0] == int(sign == 1)
        print("sign, layers, cubic ranks:", sign, dims, change)
    print("plane:", plane())
    for c, d1, d2 in [(7, 2, 3), (-1, 2, -2), (-1, 1, 1), (5, 1, 0)]:
        pair = ribbon(c, d1, d2, Matrix([[1, 2, 0], [2, 3, 0], [7, 4, 3]]))
        assert pair == (c, Rational(d2, d1))
        print("transport, ratio:", pair)
