"""Six tangent directions and ten singular images in the Segre cubic projection."""
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_segre import V, G, segre
from plane_cayley_polar import normalize, DG, HG

W = normalize(2, 3, 5)
I = set(range(6))
X = segre(W)
DX = DG.subs(dict(zip(V, X)))
HX = HG.subs(dict(zip(V, X)))


def direction(pt):
    return pt*X[0]-pt[0]*X


def projected_nodes():
    for i in sorted(I):
        t = W[:]
        t[i] = (1, 13)
        yield frozenset([i]), direction(segre(t))
    for pair in combinations(range(1, 6), 2):
        a = frozenset([0, *pair])
        yield a, direction(segre([(1, int(i in a)) for i in sorted(I)]))


def linear(pt):
    return DX.dot(pt)


def derivatives(pt):
    b = dict(zip(V, pt))
    l, q, c = linear(pt), DG.subs(b).dot(X), G.subs(b)
    u, v = HG.subs(b)*X, DG.subs(b)
    jac = 2*q*u-4*(c*DX+l*v)
    h = 2*u*u.T+2*q*HX-4*(DX*v.T+v*DX.T+l*HG.subs(b))
    assert q**2 == 4*l*c and jac == sp.zeros(5, 1)
    return h.rank()


def incidence(pair, index):
    if len(index) == 1:
        return index <= pair
    return len(pair & index) != 1


@cache
def check():
    nodes = dict(projected_nodes())
    assert sum(linear(v) == 0 for v in nodes.values()) == 6
    assert all(sp.Matrix.hstack(a, b).rank() == 2 for a, b in combinations(nodes.values(), 2))
    for pair in combinations(range(6), 2):
        on = [a for a in nodes if incidence(set(pair), a)]
        m = sp.Matrix.hstack(*[nodes[i] for i in on])
        assert len(on) == 6 and m.rank() == 3
        w = m[1:, :].T.nullspace()[0]
        assert all((w.dot(v[1:, :]) == 0) == (i in on) for i, v in nodes.items())
    return tuple(derivatives(v) for v in nodes.values())


if __name__ == '__main__':
    print('Hessian ranks on the quartic:', check())
