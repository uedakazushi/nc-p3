"""Projective lines without companions, tangent quadrics and Hesse sections."""
from itertools import combinations
import numpy as np
from flint import fmpq_poly, fmpz_mat, nmod_mat, nmod_poly
from verify_simple_radical_companion import (
    P, I, SAMPLES, alternating, check, companion, linear, mixed, rank,
)

# The other endpoints g,r of the two lines through (f,q) of SAMPLES.
ENDPOINTS = [
    ([[47,27,24,45,50,32,51,23,50],[34,52,38,48,21,4,47,21,48],[35,3,21,40,50,29,12,14,35]],
     [[15,44,27,22,38,6,28,13,40],[17,5,31,48,10,8,21,38,2],[31,31,18,47,18,9,37,13,52]]),
    ([[47,20,38,32,2,16,5,8,5],[43,20,45,45,0,8,9,28,22],[8,18,18,19,29,17,3,22,52]],
     [[34,18,0,14,49,0,24,0,0],[28,22,0,35,34,0,0,24,0],[12,27,6,34,19,24,51,26,6]]),
    ([[48,32,0,29,22,30,0,42,30],[12,9,22,14,45,2,41,51,6],[13,24,22,19,2,18,32,38,34]],
     [[8,52,40,31,17,21,51,49,0],[35,50,21,9,25,46,30,28,37],[31,49,33,30,8,33,27,31,25]])
]


def mod(a):
    return nmod_mat((a % P).tolist(), P)


def kernel(a):
    k, n = mod(a).nullspace()
    return np.array(k.tolist(), dtype=np.int64)[:, :n].T


def pivots(a):
    r, n = mod(a).rref()
    return np.argmax(np.array(r.tolist(), dtype=np.int64)[:n] != 0, axis=1)


def interpolate(values, finite):
    ring = (lambda c: nmod_poly(c, P)) if finite else fmpq_poly
    x, basis, result = ring([0, 1]), ring([1]), ring([])
    for i in range(len(values)):
        result += basis*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
        basis *= x-i
        basis = basis*pow(i+1, -1, P) if finite else basis/(i+1)
    return result


def pencil(m, n, exceptional=False):
    assert rank(m) == 48 and rank(n) == 24
    gcd = nmod_poly([], P)
    degrees = []
    rng = np.random.RandomState(501)
    for _ in range(2):
        perm = rng.permutation(81)
        rows = perm[pivots(m[perm].T)]
        vals = [int(mod((m+t*n)[rows]).det()) for t in range(25)]
        poly = interpolate(vals, True)
        degrees.append(poly.degree())
        assert all(int(poly(t)) == v for t, v in enumerate(vals))
        gcd = gcd.gcd(poly)
    assert max(degrees) == 24
    assert gcd.degree() == (6 if exceptional else 0)
    return gcd.degree()


def polar(b, c, w):
    z = b @ w @ c.T
    return [(z[i, j]-z[j, i]) % P for i, j in combinations(I, 2)]


def tangent_test(space, w):
    assert space.shape == (15, 3, 9)
    matrices = np.array([[polar(b, c, w) for b in space] for c in space])
    idx = pivots(matrices @ [1, 2, 3])
    assert len(idx) == 8
    reduced = matrices[idx][:, idx]
    assert rank(reduced @ [1, 2, 3]) == 8
    pts = [[1, i, k] for i in range(7) for k in range(7-i)]
    rng = np.random.RandomState(47)
    values = []
    for _ in range(48):
        left, right = rng.randint(P, size=(2, 6, 8))
        values.append([int(mod(left @ (reduced @ v) @ right.T).det()) for v in pts])
    assert rank(np.array(values)) == 28


def lines(j):
    rows, f, q = SAMPLES[j-1]
    f, q = np.array(f), np.array(q)
    check(j, rows, f, q)
    g, r = map(np.array, ENDPOINTS[j-1])
    w = alternating(rows)
    assert not np.any(np.array(linear(r, w)+mixed(g, w)) % P)
    assert not np.any((g @ w @ g.T) % P) and not any(polar(f, g, w))
    assert rank(np.vstack([q.ravel(), r.ravel()])) == 2
    basis = np.eye(27, dtype=np.int64).reshape(27, 3, 9)
    lin = np.array([mixed(b, w) for b in basis]).T
    u, v = [np.array([polar(b, c, w) for b in basis]).T for c in (f, g)]
    assert rank(np.vstack([lin, u, v])) == 15
    tangent_test(kernel(np.vstack([lin, u])).reshape(-1, 3, 9), w)
    pencil(companion(f, q), companion(g, q)-companion(0*f, q))
    d = pencil(companion(f, q), companion(f, r)-companion(f, 0*q), j == 2)
    print(f"PASS j={j}, joint rank 15, tangent 8/28, homogeneous degree 24, gcd degrees 0/{d}")


def radical(coeffs):
    return np.outer(coeffs, np.eye(3, dtype=np.int64).ravel())


def hesse(t):
    w = alternating([[1,0,0],[0,0,t],[0,t,0],[0,1,0],[t,0,0],[0,0,1]])
    f = radical([2,3,4])
    f[0, [0, 4]] += 2*t**3-3
    f[1, [2, 3, 7]] += [3*t, 2*t**3, 2*t**2]
    f[2, 5] += t**2
    q = radical([3,1,5])
    for i, j, k in [(0,1,2),(1,2,0),(2,0,1)]:
        y = [3,5,1][i]
        q[i, 4*i] -= y
        for b, d in [(j,k),(k,j)]:
            q[b, 3*b+d] += t*y
            q[b, 3*d+i] += t**2*y
    if t <= 7:
        assert not np.any(mixed(f, w)+linear(q, w))
        assert not np.any(f @ w @ f.T)
    return companion(f, q)


def cubic_test():
    matrices = [hesse(i) for i in range(121)]
    rng = np.random.RandomState(3839)
    gcd = fmpq_poly([])
    for _ in range(2):
        perm = rng.permutation(81)
        rows = perm[pivots(matrices[2][perm].T)]
        assert len(rows) == 48
        vals = [fmpz_mat(a[rows].tolist()).det() for a in matrices]
        poly = interpolate(vals, False)
        assert all(poly(t) == v for t, v in enumerate(vals))
        gcd = gcd.gcd(poly)
    assert gcd == fmpq_poly([0]*7+[1])
    print("PASS Hesse, degree bound 120, gcd x^7 over Q")
    check(3, [[-3,0,-1],[0,0,0],[-1,0,0],[0,0,1],[0,1,0],[0,0,0]],
          np.array([[32,46,15,28,45,31,8,18,48],[18,3,3,48,34,37,13,52,37],[14,31,5,3,30,40,51,34,14]]),
          np.array([[15,0,22,30,23,0,44,29,23],[39,32,0,0,16,31,24,42,39],[15,29,32,24,13,30,0,19,4]]))


if __name__ == "__main__":
    for j in (1, 2, 3):
        lines(j)
    cubic_test()
