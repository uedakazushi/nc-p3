"""The two order-three wall systems and their triangular move.

The lattice calculation is integral.  Two independent point configurations
are tested over F_1009, on a nodal quartic and a smooth Fermat cubic.
"""
from itertools import combinations
from pathlib import Path
import sys

from flint import nmod_mat
import numpy as np
import sympy as sp

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from computations.octad_coupled import P, kernel
from research.octad_descent import EXCEPTIONS, INTER, R, X

J = (1, 2, 4, 6)
A = J[1:]
B = (3, 5, 7)
H = pow(11, (P-1)//3, P)


def numerical():
    eye = sp.eye(10)
    e = [eye[:, j] for j in range(10)]
    u, v = e[8:]
    chi = eye.copy()
    for j in range(8):
        chi[j, 8], chi[j, 9] = 1, 3
    chi[8, 9] = 4
    kinv = chi.T.inv()*chi
    g = eye
    for a, b in zip(A, B):
        root = e[1]+sum((e[i] for i in A if i != a), sp.zeros(10, 1))+e[b]-3*u+v
        g = (eye - root*root.T*chi)*g
    assert g*g == eye and g.T*chi*g == chi
    m = kinv*g
    arms = [u-q for q in e]
    new = [kinv*q for q in e]
    assert m*e[0] == new[0] and m*arms[1] == kinv*arms[1]
    assert m*u == sum((arms[i] for i in A), sp.zeros(10, 1)) - 2*e[1]+new[0]
    assert m*v == sum((new[i] for i in B), sp.zeros(10, 1)) - 2*arms[0]+kinv*arms[1]
    for a, b in zip(A, B):
        assert m*e[b] == sum((arms[i] for i in A if i != a), sp.zeros(10, 1)) - e[1]
        assert m*arms[a] == sum((new[i] for i in B if i != b), sp.zeros(10, 1)) - arms[0]
    z = sp.Matrix([3, -3, -1, 1, -1, 1, -1, 1])/2
    for x in [e[i]-e[7] for i in range(7)] + [sum(e[:4], v-3*u)]:
        assert (g*x)[9]-x[9] == z.dot(x[:8])
    return z.dot(z)


def wall_cone(n):
    f = list(EXCEPTIONS)[n-1]
    names = {''.join(str(i+1) for i, a in enumerate(X[j]) if a) for j in f}
    common = {'1234', '1256', '1278', '3458', '3678', '4567'}
    assert names == common | {'1357'} | ({'1468'} if n == 11 else set())
    roots = sp.Matrix(R[[i for i in f if X[i, 0] == X[i, 1]]].tolist())
    assert roots.rank() == 5 and sp.ones(1, 6)*roots == sp.zeros(1, 8)
    c, d = sp.symbols('c d')
    t = sp.Matrix([c, -c, d, -d, d, -d, d, -d])
    assert roots*t == sp.zeros(6, 1)
    moves = R[(INTER[:, list(f)] >= 2).all(axis=1)]
    if n == 11:
        assert not len(moves)
    else:
        assert set(sp.Matrix(moves.tolist())*t/2) == {c+3*d, -c+3*d}
    return len(names), len(moves)


def nodal(s=2, moved=False):
    a = s*s*pow(11, (P-1)//9, P) % P
    q = pow(s, 3, P)
    assert pow(a, 3, P) == q*q*H % P
    polar = q*q*H % P
    pts = [1, q*(H if moved else 1) % P]
    for i in range(3):
        t = a*pow(H, i, P) % P
        pts.extend([t, q*pow(t, -1, P)*(1 if moved else H) % P])
    assert len(set(pts)) == 8
    return np.array([[(t**4 + polar) % P, t, t*t % P, t**3 % P] for t in pts])


def fermat(moved=False):
    # The cubics x^3+y^3+z^3=0 have nine flexes on the coordinate axes.
    # Project |2H-2p|, for p=(1:-1:0), by four explicit quadrics.
    pts = [(1, -1, 0), (1, -pow(H, 1+moved, P), 0)]
    for i in range(3):
        pts.extend([(0, 1, -pow(H, i, P)), (-pow(H, 2-i-moved, P), 0, 1)])
    assert len(set(pts)) == 8
    assert all((x**3+y**3+z**3) % P == 0 for x, y, z in pts)
    return np.array([[0, 0, 0, 1]] + [[x*(x+y), y*(x+y), z*(x+y), z*z]
                                      for x, y, z in pts[1:]]) % P


def walls(x):
    return tuple(j for j, subset in enumerate(combinations(range(8), 4))
                 if kernel(x[list(subset)]).size)


def inverse(x):
    return np.array(nmod_mat(x.tolist(), P).inv().tolist(), dtype=np.int64)


def planes(x):
    """All four conic tests, plus the plane from multiplication of cubics."""
    y = kernel(x.T).T
    c = x @ inverse(x[list(J)]) % P
    matrix = np.array([[pow(int(v), -1, P) for v in row] for row in c[list(B)]])
    n = kernel(matrix)
    assert n.shape == (1, 4) and n.all()
    assert all(kernel(matrix[:, list(cols)]).size == 0 for cols in combinations(range(4), 3))
    assert c[0, 0] == 0 and c[0, 1:].all()
    # The quadratic Cremona rows and the restrictions to the four arms.
    rows = np.vstack([matrix[:, 1:], [pow(int(v), -1, P) for v in c[0, 1:]]])
    for j, k in combinations(range(3), 2):
        line = kernel(rows[[j, k]])
        assert line.shape == (1, 3) and line.all() and (line @ rows[3] % P).all()
    z = x @ kernel(x[[1]]).T % P
    y0 = y @ kernel(y[[1]]).T % P
    tensors = kernel(np.array([np.kron(u, v) for u, v in zip(z, y0)])).reshape(-1, 3, 3)
    assert len(tensors) == 3
    nu = []
    for j in A:
        ray = kernel(np.array([z[j] @ mat for mat in tensors]).T)
        assert ray.shape == (1, 3)
        nu.append(ray[0])
        form = np.tensordot(ray[0], tensors, axes=1) % P
        assert (form @ y0[0] % P).any()
    assert not kernel(np.array(nu)).size
    return len(tensors), len(nu)


def evaluation(x):
    """Cokernel of the two-row evaluation by the three arms, through degree 4."""
    y = kernel(x.T).T
    t = y @ kernel(y[[0]]).T % P
    lines = np.array([[1, 0], [0, 1], [-1, -1]])
    relations = np.array([np.kron(row, t[j]) for row, j in zip(lines, B)])
    dims = [len(kernel(relations))]
    for n, (u, v) in enumerate(((t, x), (x, y), (y, x))):
        last = np.array([np.kron(a, b) for a, b in zip(u, v)])
        relations = np.vstack([np.kron(relations, np.eye(4, dtype=int)),
                               np.kron(np.eye(2 if not n else relations.shape[1]//4,
                                              dtype=int), last)])
        dims.append(len(kernel(relations)))
    return tuple(dims)


if __name__ == "__main__":
    print("Squared length:", numerical())
    for k, model in [(6, nodal), (11, fermat)]:
        print("System, walls, ordinary moves:", k, *wall_cone(k))
        for moved in [False, True]:
            x = model(moved=moved)
            reordered = x[[0, 1, 2, 3, 6, 7, 4, 5]] if moved else x
            assert walls(reordered) == list(EXCEPTIONS)[k-1]
            print("Moved:", moved, "planes:", planes(x), "evaluation:", evaluation(x))
