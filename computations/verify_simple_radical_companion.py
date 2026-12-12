"""Full rank witnesses on the three strata of the marked alternating form."""
from itertools import combinations, combinations_with_replacement, product
import numpy as np
from flint import nmod_mat
from verify_mixed_bracket_reconstruction import brackets, units

P = 53
I = range(3)
# B in symmetric order 00,01,02,11,12,22, then rows f(v_i), q(t_i) in V times T.
SAMPLES = [
    ([[1,0,0],[2,0,0],[3,0,0],[1,4,7],[5,6,8],[8,3,9]],
     [[26,3,49,39,38,37,16,6,10],[33,19,45,5,42,24,23,30,3],[38,52,51,29,32,11,20,38,14]],
     [[4,16,38,35,33,14,6,8,31],[0,31,1,49,49,21,46,49,21],[16,19,51,28,14,17,27,2,46]]),
    ([[1,2,0],[2,3,0],[4,5,0],[3,8,0],[5,7,0],[1,8,6]],
     [[19,36,32,49,47,31,20,24,7],[49,44,11,8,20,51,16,45,33],[10,14,38,44,46,43,14,20,38]],
     [[38,48,0,42,21,0,42,0,0],[31,40,0,21,27,0,0,42,0],[4,36,49,10,6,16,16,44,14]]),
    ([[1,2,3],[2,4,5],[3,5,6],[4,7,8],[5,8,9],[6,9,11]],
     [[9,10,30,37,33,40,26,1,44],[32,51,32,36,47,8,19,8,16],[42,27,40,2,18,12,19,5,40]],
     [[7,23,46,34,21,27,7,43,4],[32,38,27,19,30,14,46,0,49],[23,43,21,46,16,51,17,27,2]])
]


def rank(a):
    return nmod_mat((a % P).tolist(), P).rank()


def alternating(rows):
    b = np.zeros((3, 3, 3), dtype=np.int64)
    for (i, j), v in zip(combinations_with_replacement(I, 2), rows):
        b[i, j] = b[j, i] = v
    return np.array([[b[i, j, (-s-t) % 3]*((t-s+1) % 3-1)
                      for j, t in product(I, I)] for i, s in product(I, I)])


def mixed(a, w):
    m = (a @ w).reshape(3, 3, 3)
    return [m[i, j, k]-m[j, i, k] for i, j in combinations(I, 2) for k in I]


def linear(a, w):
    m = (a @ w).reshape(3, 3, 3)
    return [m[i, j, k]+m[k, j, i] for i, k in combinations_with_replacement(I, 2) for j in I]


def companion(f, q):
    # The common minus from writing graph equations with a minus is immaterial.
    F = f.reshape(3, 3, 3).transpose(2, 1, 0)
    Q = q.reshape(3, 3, 3).transpose(1, 0, 2)
    basis = [np.eye(3, dtype=np.int64)[i, :, None, None]*b
             for i in I for b in units(P).astype(np.int64)]
    return np.array([brackets(b, F).ravel() for b in basis] +
                    [brackets(Q, b).transpose(2, 3, 0, 1).ravel() for b in basis]).T


def check(j, rows, f, q):
    w = alternating(rows)
    h = np.diag([int(i < j) for i in I]).ravel()
    assert not np.any(w @ h) and rank(w) == 8
    assert not np.any(np.array(linear(q, w)+mixed(f, w)) % P)
    assert not np.any((f @ w @ f.T) % P)
    basis = np.eye(27, dtype=np.int64).reshape(27, 3, 9)
    jq = np.array([linear(z, w) for z in basis])
    jf = np.array([mixed(z, w)+[(z @ w @ f.T+f @ w @ z.T)[a, b]
                                for a, b in combinations(I, 2)] for z in basis])
    assert rank(jq) == 18-int(j == 1) and rank(jf) == 12
    m = companion(f, q)
    assert m.shape == (81, 48) and rank(m) == 48
    print(f"PASS F_53, j={j}, alternating rank 8, Jacobians {rank(jq)},12, companion rank 48")


if __name__ == "__main__":
    for j, (rows, f, q) in enumerate(SAMPLES, 1):
        check(j, rows, np.array(f), np.array(q))
