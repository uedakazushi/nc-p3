"""Closed representatives in the intersection of Q_{4,2} and O_8. Exact identities over Q and Q(i)."""
from itertools import combinations, product

from sympy import I, Matrix, diag, expand, eye, groebner, prod, symbols, zeros

D = range(4)
PAIRS = list(combinations(D, 2))
WORDS = [(x, y, z, x ^ y ^ z ^ 1) for x, y, z in product(D, repeat=3)]
q = (1, 1, 1, -1)


def mu(x, y):
    return -1 if x & 1 and y & 2 else 1


def twist(word):
    return prod(mu(x, y) for x, y in combinations(word, 2))


def blocks():
    a, b, c, d, e, f, g, h, m, n = pars = symbols("a b c d e f g h m n")
    thick = Matrix([[a, b, c, d], [b, a, -d, -c],
                    [c, -d, m, n], [-d, c, -n, -m]])
    thin = Matrix([[e, f, c, d], [f, -e, -d, c],
                   [c, -d, g, h], [-d, -c, -h, g]])
    mats = [thick, thick.T, thin, thin.T]
    # Two positive exchanges on v and two transported exchanges on its twist.
    coeff = Matrix([mats[x ^ y][x, z] for x, y, z, _ in WORDS]).jacobian(pars)
    equations = []
    for j, (x, y, z, u) in enumerate(WORDS):
        for other, sign, twisted in [
            ((z, y, x, u), 1, False), ((x, u, z, y), 1, False),
            ((z ^ 1, y, x ^ 1, u), q[z] * q[x ^ 1], True),
            ((x, u ^ 1, z, y ^ 1), q[u ^ 1] * q[y], True),
        ]:
            if twisted:
                sign *= twist(WORDS[j]) * twist(other)
            equations.append(eye(64)[j, :] - sign * eye(64)[WORDS.index(other), :])
    linear = Matrix.vstack(*equations)
    assert linear.rank() == 54 and coeff.rank() == 10 and (linear * coeff).is_zero_matrix
    delta = a**2 - b**2
    sub = {c: 1, d: I, e: 1, f: -I, g: 1, h: I, m: 2*I*b/delta, n: 2*I*a/delta}
    mats = [M.subs(sub) for M in mats]
    assert mats[0].rank() == 2 and mats[2].rank() == 1
    return a, b, delta, mats


def exterior_test(a, b, delta, mats):
    # A basis for the annihilator of the twisted first relation space.
    basis = []
    for color, M in enumerate(mats):
        width = 2 if color < 2 else 1
        rows = diag(*[mu(i, i ^ color) for i in D]) * M[:, :width]
        assert rows[:width, :].det() == (delta if width == 2 else 1)
        for v in rows.T.nullspace():
            w = v.applyfunc(lambda x: (x*delta).cancel()) if width == 2 else v
            assert (w.T * rows).applyfunc(expand).is_zero_matrix
            basis.append(Matrix(4, 4, lambda i, j: w[i] if i ^ j == color else 0))
    # The last coordinates of each color are free in the nullspace basis.
    for off, width in [(0, 2), (2, 2), (4, 1), (7, 1)]:
        for k in range(4-width):
            for j in range(width, 4):
                color = [0, 0, 1, 1, 2, 2, 2, 3, 3, 3][off]
                assert basis[off+k][j, j ^ color] == (delta if width == 2 else 1)*int(j == width+k)
    weights = [(0, 2, 1), (1, 3, 1), (4, 7, 2*a*delta),
               (4, 8, -I*delta*(a-I*b)), (4, 9, -delta*(a+I*b)),
               (5, 7, -I*delta*(a-I*b)), (5, 8, 2*I*b*delta),
               (6, 7, delta*(a+I*b)), (6, 9, -2*I*b*delta)]
    for i, j in PAIRS:
        block = zeros(4)
        for r, s, c in weights:
            block += c * (basis[r][i, :].T * basis[s][j, :]
                          - basis[s][i, :].T * basis[r][j, :])
        assert (block + block.T).applyfunc(expand).is_zero_matrix


def witness(a, b, mats):
    # The criterion uses the untwisted tensor.
    mats = [M.subs({a: 2, b: 1}) for M in mats]
    def tensor(x, y, z, u):
        return mats[x ^ y][x, z] if x ^ y ^ z ^ u == 1 else 0
    def opposite(i, j):
        return tensor(i//4, j//4, i % 4, j % 4)
    assert Matrix(16, 16, opposite).rank() == 8
    R = []
    for color, M in enumerate(mats):
        assert M.rank() == (2 if color < 2 else 1)
        for v in M.columnspace():
            R.append(Matrix(4, 4, lambda i, j: v[i] if i ^ j == color else 0))
    t = symbols("t:6")
    L = sum((c*A for c, A in zip(t, R)), zeros(4))
    minors = [L.extract(i, j).det() for i, j in product(PAIRS, repeat=2)]
    assert groebner(minors, *t, extension=I, order="grevlex").is_zero_dimensional
    x = symbols("x:4")
    triples = list(combinations(D, 3))
    for side in [R, [A.T for A in R]]:
        M = Matrix.hstack(*(A*Matrix(x) for A in side))
        minors = [expand(M.extract(i, j).det()) for i in triples
                  for j in combinations(range(6), 3)]
        assert groebner(minors, *x, extension=I, order="grevlex").is_zero_dimensional


if __name__ == "__main__":
    a, b, delta, matrices = blocks()
    exterior_test(a, b, delta, matrices)
    witness(a, b, matrices)
    print("PASS: 10-dimensional linear system, exterior kernel, AS witness (2,1)")
