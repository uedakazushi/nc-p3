"""Simultaneous motion of two points of an octad.

The lattice and the wall certificate use integers.  The independent checks of
the pencil and the two evaluation maps use a nodal example reduced mod 1009.
"""
from itertools import combinations

import numpy as np
import sympy as sp
from flint import nmod_mat


WALLS = ("1234", "1256", "1357", "1467", "2368", "2478", "4568")
P = 1009


def pairings(indices):
    if not indices:
        yield ()
        return
    i, *other = indices
    for j in other:
        for tail in pairings([k for k in other if k != j]):
            yield ((i, j),) + tail


def lattice():
    eye = sp.eye(10)
    e = [eye[:, j] for j in range(10)]
    u, v = e[8:]
    chi = eye.copy()
    for j in range(8):
        chi[j, 8], chi[j, 9] = 1, 3
    chi[8, 9] = 4
    r = sp.Matrix([[1] * 8 + [2, 2]])
    d = sp.Matrix([[0] * 8 + [1, 3]])
    delta = sum(e[:8], sp.zeros(10, 1)) - 6*u + 2*v
    k_inv = eye + (v-u)*r + delta*d
    assert chi.T*k_inv == chi
    d0 = 2*u - e[0] - e[7]
    line = d0 - u
    all_actions = set()
    for pairs in pairings(list(range(1, 7))):
        g = eye
        for i, j in pairs:
            alpha = e[0] + e[7] + e[i] + e[j] - 3*u + v
            g = (eye - alpha*alpha.T*chi)*g
            g.col_swap(i, j)
        g.col_swap(0, 7)
        assert g*g == eye and g.T*chi*g == chi
        m = k_inv*g
        assert m*u == 2*line + v and m*v == k_inv*d0 + line
        for s in (0, 7):
            assert m*(u-e[s]) == k_inv*(u-e[7-s])
        for i in range(1, 7):
            assert m*e[i] == d0-e[i]
        basis = [e[i]-e[7] for i in range(7)] + [sum(e[:4], v-3*u)]
        for x in basis:
            assert g*x == -x + (2*x[9]-x[0]-x[7])*delta
        all_actions.add(tuple(g))
    return len(all_actions)


def wall_certificate():
    walls = sp.Matrix([[int(str(i) in name) for i in range(1, 9)]
                       for name in WALLS])
    roots = 2*walls - sp.ones(7, 8)
    weight = sp.Matrix([1, 1, 3, 1, 2, 2, 2])
    direction = sp.Matrix([-3] + [1]*6 + [-3])
    assert roots.T*weight == sp.zeros(8, 1) and roots*direction == sp.zeros(7, 1)
    assert all(max(len(set(s).intersection(t)) for t in WALLS) >= 3
               for s in combinations("12345678", 4))
    coeff = walls[:, [0, 2, 3, 4, 5, 6]].row_join(-sp.ones(7, 1))
    a = sp.Matrix([0] + [1]*6 + [0])
    h = sp.Matrix([2, 0, 1, 2, 5, 4, 3, 0])
    assert walls*a == 3*sp.ones(7, 1)
    assert all((x-5) % 6 == 0 for x in walls*h)
    assert sum(a) == 6 and (sum(h)-10) % 6 == 1
    return roots.rank(), coeff.det()


def kernel(rows):
    """Return row vectors spanning the right kernel over the prime field."""
    matrix = nmod_mat((rows % P).tolist(), P)
    cols, n = matrix.nullspace()
    return np.array(cols.tolist(), dtype=np.int64)[:, :n].T


def nodal_points(a=2):
    h = pow(11, (P-1)//6, P)
    assert pow(h, 3, P) == P-1 and pow(h, 2, P) != 1
    pts = [h*h % P] + [a*pow(h, i, P) % P for i in (0, 1, 2, 5, 4, 3)] + [1]
    assert len(set(pts)) == 8
    polar = a**3*pow(h, 5, P) % P

    def embed(t, l):
        # A hyperplane cuts four points with product l.
        return [(l + t**4) % P, t, t*t % P, t**3 % P]

    x = np.array([embed(t, polar) for t in pts])
    y = np.array([embed(t, polar*h) for t in pts])
    new = np.array([embed(t*h if j in (0, 7) else t, polar*h*h)
                    for j, t in enumerate(pts)])
    found = tuple(''.join(str(j+1) for j in subset)
                  for subset in combinations(range(8), 4)
                  if kernel(x[list(subset)]).shape[0])
    assert found == WALLS
    assert kernel(np.array([np.kron(u, v) for u, v in zip(x, y)]).T).shape == (1, 8)
    return x, y, new


def joined_planes(a=2):
    x, y, new = nodal_points(a)
    w = x @ kernel(x[[0, 7]]).T % P
    blocks = []
    for s in (0, 7):
        vs = y @ kernel(y[[s]]).T % P
        product = kernel(np.array([np.kron(u, v) for u, v in zip(w, vs)]))
        assert product.shape == (1, 6)
        phi = product.reshape(2, 3)
        assert kernel(phi).shape == (1, 3)
        images = vs @ phi.T % P
        # The projection from the new s-point must equal the old plane.
        plane = new @ kernel(new[[s]]).T % P
        rows = []
        for src, dest in zip(plane[1:7], vs[1:7]):
            for form in kernel(dest[None, :]):
                rows.append(np.kron(src, form))
        hom = kernel(np.array(rows))
        assert hom.shape == (1, 9) and not kernel(hom.reshape(3, 3)).size
        blocks.append((phi, vs, images))
    (f, vp, wp), (g, vq, wq) = blocks
    rows = []
    for j in range(1, 7):
        assert wp[j].any() and wq[j].any()
        assert (wp[j, 0]*wq[j, 1]-wp[j, 1]*wq[j, 0]) % P == 0
        i = int(wp[j, 0] == 0)
        rows.append(np.r_[vp[j]*wq[j, i], vq[j]*wp[j, i]] % P)
    rows = [np.r_[np.zeros(3, dtype=int), kernel(g)[0]]] + rows
    rows += [np.r_[kernel(f)[0], np.zeros(3, dtype=int)]]
    joined = np.array(rows)
    assert not (joined @ np.c_[f, -g].T % P).any()
    constraints = np.array([np.kron(t, form) for t, j in zip(new, joined)
                            for form in kernel(j[None, :])])
    change = kernel(constraints)
    assert change.shape == (1, 24)
    return 4 - kernel(change.reshape(4, 6).T).shape[0]


def evaluation(first, a=2):
    """Graded dimensions from degree one to four of either cokernel."""
    x, y, _ = nodal_points(a)
    w = x @ kernel(x[[0, 7]]).T % P
    ident = np.eye(2, dtype=int)
    rel = np.array([np.kron(u, v) for u, v in zip(w, y)])
    if first:
        rel = np.kron(ident, rel)
        rel = np.vstack((rel, np.kron(ident.reshape(1, 4), np.eye(4, dtype=int))))
    dims = [3 if first else 2, len(kernel(rel))]
    for n, (left, right) in enumerate(((y, x), (x, y)), 3):
        rr = np.array([np.kron(u, v) for u, v in zip(left, right)])
        rel = np.kron(rel, np.eye(4, dtype=int))
        rel = np.vstack((rel, np.kron(np.eye(rel.shape[1]//16, dtype=int), rr)))
        if n == 3 and not first:
            rel = np.vstack((rel, np.kron(np.eye(8, dtype=int), x[[0, 7]])))
        dims.append(len(kernel(rel)))
    return tuple(dims)


if __name__ == "__main__":
    print("Distinct numerical actions:", lattice())
    print("Wall rank and determinant:", wall_certificate())
    print("Nodal pencil, joined rank:", joined_planes())
    print("Evaluation cokernels:", evaluation(True), evaluation(False))
