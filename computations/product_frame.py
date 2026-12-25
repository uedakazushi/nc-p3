"""A pair of quintic pencils reconstructed from four points and a cubic."""
from itertools import combinations, permutations
from math import comb

import sympy as sp
from flint import nmod_mat

from product_dynamics import U, plane_rank
from product_theta import alternate, recover

MARKS = (*sp.eye(3).columnspace(), -sp.ones(3, 1))
WEIGHTS = (1, 2, 4, 7)
CROSS = ((0, 1), (0, 2), (1, 2))


def conic(a, b):
    q = sp.zeros(3)
    for (i, j), c in zip(CROSS, (a, b, -a-b), strict=True):
        q[i, j] = q[j, i] = c
    return q


FIRST_Q = conic(1, 2)
SECOND_Q = conic(2, -3)


def polarization():
    u = sp.Matrix(U)
    return sum((c*x.dot(u)*x*x.T for c, x in zip(WEIGHTS, MARKS, strict=True)),
               sp.zeros(3))


def complement(q):
    # A complement to t(U) in q-perp. The first matrix is sum c_i l_i^2.
    sigma = sum((c*x*x.T for c, x in zip(WEIGHTS, MARKS, strict=True)),
                sp.zeros(3))
    w = sp.ones(3, 1).cross(sp.Matrix([q[i, j] for i, j in CROSS]))
    d = sp.zeros(3)
    for (i, j), value in zip(CROSS, w, strict=True):
        d[i, j] = d[j, i] = value
    metric = sp.eye(3)+sp.ones(3)
    return sigma, metric*d*metric


def matrix():
    u = sp.Matrix(U)
    x, y, z = U
    right = sp.Matrix.hstack(*(a*u for a in complement(FIRST_Q)))
    bottom = sp.Matrix.hstack(*(a*u for a in complement(SECOND_Q))).T
    l = sp.Matrix([[3*x-y+2*z, x+y+3*z], [x-2*y-z, -2*x+4*y-z]])
    return polarization().row_join(right).col_join(bottom.row_join(l))


def check_cubic(cubic, p=1009):
    """Jacobian span in degree four, in characteristic p."""
    f = sp.Poly(cubic, *U, domain=sp.ZZ)
    if not f.is_homogeneous or f.total_degree() != 3 or not sp.isprime(p):
        raise ValueError("expected a ternary cubic and a prime")
    basis = [x**i*y**j*z**(4-i-j) for x, y, z in [U]
             for i in range(5) for j in range(5-i)]
    rows = []
    for u in U:
        for i, v in enumerate(U):
            for w in U[i:]:
                g = f.diff(u)*sp.Poly(v*w, *U)
                rows.append([int(g.coeff_monomial(m)) for m in basis])
    return nmod_mat(rows, p).rank(), comb(6, 2)


def matching_action():
    """Induced action on three partitions and six lift differences."""
    letters = set(range(4))
    edges = list(combinations(sorted(letters), 2))
    pairs = [(edge, tuple(sorted(letters-set(edge)))) for edge in edges[:3]]
    label = {}
    for i, j in combinations(range(3), 2):
        for a in range(2):
            for b in range(2):
                x, y = set(pairs[i][a]), set(pairs[j][b])
                edge = tuple(sorted((x & y) | (letters-(x | y))))
                key = tuple(sorted((tuple(sorted(x)), tuple(sorted(y)))))
                label[key] = edge
    actions = set()
    for s in permutations(range(4)):
        def move(edge):
            return tuple(sorted(s[i] for i in edge))

        for (x, y), z in label.items():
            if label[tuple(sorted((move(x), move(y))))] != move(z):
                raise ArithmeticError("edge labels do not commute with permutations")
        actions.add(tuple(move(e) for e in edges))
    return len(set(label.values())), len(actions)


def frame_check():
    m = matrix()
    curve = sp.Poly(m.det(method="domain-ge"), *U, domain=sp.ZZ)
    t = polarization()
    u = sp.Matrix(U)
    cubic = (u.T*t*u)[0]
    base, hessian = check_cubic(cubic), check_cubic(t.det())
    for rep, expected in ((m, FIRST_Q), (m.T, SECOND_Q)):
        psi, q, _ = recover(rep)
        if psi != sp.eye(5)[:, :3] or q != expected/expected[1, 2]:
            raise ArithmeticError("wrong recovered conic or symmetrizer")
    return plane_rank(curve), base, hessian, alternate(m).rank(), alternate(m.T).rank()


if __name__ == "__main__":
    print("quintic, cubic, Hessian, alternations", frame_check())
    a, b = sp.symbols("a b")
    print("singular conics", sp.factor((a*FIRST_Q+b*SECOND_Q).det()))
    print("edges and group order", matching_action())
