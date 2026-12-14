"""Elliptic ternary bases with linear part of order 3 or 4. No graded atlas input."""
from itertools import product
from flint import nmod_mat
import sympy as sp
from verify_elliptic_fixed_ore import add, points, kernel
from verify_external_finite_window import linear_certificate

P = 109


def top(relations, order, root):
    # Solve (R tensor I)c = (I tensor R)d.
    def entry(i, j, k, u, v):
        return (relations[u][3*i+j] if k == v else 0,
                -relations[u][3*j+k] if i == v else 0)

    def row(i, j, k):
        pairs = [entry(i, j, k, u, v) for u, v in product(range(3), repeat=2)]
        return [a % P for a, _ in pairs] + [b % P for _, b in pairs]

    m = nmod_mat([row(*w) for w in product(range(3), repeat=3)], P)
    c, = kernel(m)
    # Rows of the second coefficient block are indexed by the relation.
    A = nmod_mat(3, 3, c[:9], P)
    C = nmod_mat(3, 3, c[9:], P).transpose()
    D = C*A.transpose().inv()
    if order == 3:
        assert D**3 == nmod_mat([[root,0,0],[0,root,0],[0,0,root]], P)
        assert D != nmod_mat([[int(D[0,0]) if i == j else 0 for j in range(3)]
                              for i in range(3)], P)
    else:
        assert D == nmod_mat([[1,0,0],[0,P-1,0],[0,0,P-root]], P)
    return [int(z) for z in (nmod_mat(27, 9, [int(m[i, j]) for i in range(27)
                                               for j in range(9)], P)
                             * nmod_mat(9, 1, c[:9], P)).entries()]


def certify(relations, order, root):
    w = top(relations, order, root)
    W = []
    for word in product(range(4), repeat=4):
        if word.count(3) != 1:
            W.append(0)
        else:
            a, b, c = [j for j in word if j < 3]
            W.append((-1)**word.index(3)*w[9*a+3*b+c] % P)
    result = linear_certificate(dict(tensor=W, prime=P))
    assert result['affine_orbit_dimension_lower_bound'] == 60
    assert result['affine_tangent_dimension_upper_bound'] == (60 if order == 3 else 61)
    return result


def order_three():
    curve = [None, *points(P)]
    candidates = [p for p in curve if add(p, add(p, p, P), P) in [(0, 1), (0, P-1)]]
    assert len(curve) == 108 and len(candidates) == 18
    for omega in (45, 63):
        assert (omega**2 + omega + 1) % P == 0
        for p in candidates:
            rows = []
            for x in curve:
                y = add(p, None if x is None else (omega*x[0] % P, x[1]), P)
                l = (0, 0, 1) if x is None else (1, *x)
                r = (0, 0, 1) if y is None else (1, *y)
                rows.append([a*b % P for a in l for b in r])
            S = kernel(nmod_mat(rows, P))
            assert len(S) == 3
            result = certify(S, 3, omega)
        print(omega, len(candidates), result)


def order_four():
    x, y, i = sp.symbols("x y i")
    pairs = [sp.rem(a*b, y*y-x**3+x, y) for a in [1, x, y] for b in [x*x, x, i*y]]
    rel = sp.Matrix([[-1, 0, 0, 0, 1, 0, 0, 0, 0],
                     [0, 0, 0, 0, 0, i, 0, 1, 0],
                     [0, i, 0, -i, 0, 0, 0, 0, 1]])
    assert all(sp.rem(z, i*i+1, i) == 0 for z in rel*sp.Matrix(pairs))
    A = sp.Matrix([[i, 0, 0], [0, 0, i], [0, 1, 0]])
    B = sp.Matrix([[i, 0, 0], [0, 0, -1], [0, 1, 0]])
    diff = sp.kronecker_product(rel.T, sp.eye(3))*A.reshape(9, 1) - \
        sp.kronecker_product(sp.eye(3), rel.T)*B.reshape(9, 1)
    assert all(sp.rem(z, i*i+1, i) == 0 for z in diff)
    assert A[0, :].T == B[:, 0]
    for t in range(P):
        if (t*t+1) % P == 0:
            print(t, certify([[int(x) % P for x in row]
                              for row in rel.subs(i, t).tolist()], 4, t))


if __name__ == '__main__':
    assert __debug__
    order_four()
    order_three()
