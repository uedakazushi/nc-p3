"""Exact certificates for the two-pair octad move and the small orders."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import sympy as sp

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from research.octad_descent import EXCEPTIONS, INTER, R, X


# Four times the slack vector is c - A(2 tau), where c has entries 0 or 4.
# The positive relations below have the wall rows first, then the moves.
CERTIFICATES = {
    1: "1111111111", 2: "11112211", 3: "11111111", 4: "1111111111",
    5: "11111221", 7: "1111111111", 8: "11111221", 9: "11111111",
    10: "1131222",
}


def slacks(weights, total):
    if not weights:
        if total == 0:
            yield ()
        return
    first = weights[0]
    for u in range(total//first + 1):
        for v in slacks(weights[1:], total - u*first):
            yield (u,) + v


def certify(index):
    f = list(EXCEPTIONS)[index-1]
    c, u = EXCEPTIONS[f]
    moves = R[(INTER[:, list(f)] >= 2).all(axis=1)]
    weights = tuple(map(int, CERTIFICATES[index]))
    a = sp.Matrix(np.r_[-R[list(f)], moves].tolist())
    assert a.T*sp.Matrix(weights) == sp.zeros(8, 1)
    direction = sp.Matrix(u)
    direction = direction/sp.igcd(*u)
    assert sum(direction) == 0 and a*direction == sp.zeros(a.rows, 1)
    j = next(j for j in range(8) if abs(direction[j]) == 1)
    b = a.col_join(sp.ones(1, 8)).col_join(sp.eye(8)[j, :])
    rows = list(b.T.rref()[1])
    inverse = b[rows, :].inv()
    assert b.rank() == 8 and a.rank() == 6
    feasible = set()
    tried = 0
    consistent = 0
    for slack in slacks(weights, sum(weights[len(f):])):
        tried += 1
        value = tuple(int(i >= len(f)) - n for i, n in enumerate(slack))
        rhs = sp.Matrix([4*v for v in value] + [0, 0])
        y = inverse*rhs[rows, :]
        if b*y != rhs:
            continue
        consistent += 1
        if not all(v.is_Integer for v in y):
            continue
        for m in range(16):
            z = y + m*direction
            if all((x-z[0]) % 2 == 0 for x in z) and (z.dot(z)-8*z[0]) % 16 == 0:
                feasible.add(value)
    assert feasible == {(0,)*a.rows}
    if sum(c)//2 in (2, 4):
        assert sorted(direction) == [-1, -1, 0, 0, 0, 0, 1, 1]
        assert (sp.Matrix(X[list(f)].tolist())*direction).is_zero_matrix
    else:
        assert sorted(direction) == [-1]*6 + [3]*2 or sorted(-direction) == [-1]*6 + [3]*2
        assert (sp.Matrix(X[list(f)].tolist())*direction).is_zero_matrix
    return sum(c)//2, len(moves), tried, consistent


def numerical():
    """Calculate the three orthogonal factorizations for the four loose points."""
    eye = sp.eye(10)
    e = [eye[:, j] for j in range(10)]
    u, v = e[8:]
    chi = eye.copy()
    for j in range(8):
        chi[j, 8], chi[j, 9] = 1, 3
    chi[8, 9] = 4
    kinv = chi.T.inv()*chi
    pi = eye.copy()
    pi.col_swap(0, 1)
    pi.col_swap(2, 3)
    actions = set()
    for j in (5, 6, 7):
        h = pi.copy()
        for i, l in ((4, j), tuple(k for k in (5, 6, 7) if k != j)):
            alpha = e[0] + e[1] + e[i] + e[l] - 3*u + v
            h.col_swap(i, l)
            h = (eye - alpha*alpha.T*chi)*h
        assert h**2 == eye and h.T*chi*h == chi
        m = kinv*h
        assert m*u == u-e[0]-e[1]+kinv*(e[2]+e[3])
        assert m*v == v-2*u+e[2]+e[3]+kinv*(2*u-e[0]-e[1])
        for i in (0, 1):
            assert m*(u-e[i]) == kinv*(u-e[1-i])
            assert m*e[i+2] == kinv*e[3-i]
        for i in range(4, 8):
            assert m*e[i] == 2*u-e[0]-e[1]-e[i]
        basis = [e[i]-e[7] for i in range(7)] + [sum(e[:4], v-3*u)]
        for x in basis:
            assert (h*x)[9]-x[9] == -x[0]-x[1]+x[2]+x[3]
        actions.add(tuple(h))
    return len(actions)


if __name__ == "__main__":
    print("Distinct actions:", numerical())
    for index in CERTIFICATES:
        print(index, *certify(index))
