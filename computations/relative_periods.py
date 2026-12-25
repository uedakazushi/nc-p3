"""Interpolation of the anti-invariant Kodaira-Spencer classes at P^3.

A nonzero determinant modulo a prime suffices to certify a nonempty
open set over Q. No smoothness assertion is needed at this witness.
"""

from itertools import combinations, combinations_with_replacement, count

from flint import nmod_mat

P = 1009
PAIRS = tuple(combinations(range(4), 2))
SYM = tuple(combinations_with_replacement(range(4), 2))
FRAME = tuple((i, j) for i in range(4) for j in range(4) if (i, j) != (3, 3))


def delta(q):
    """The six upper entries of X*q - q*X^t as a matrix acting on X."""
    def value(i, j):
        return q[SYM.index(tuple(sorted((i, j))))]

    return [[int(a == i) * value(j, b) - int(b == i) * value(j, a)
             for i, j in FRAME] for a, b in PAIRS]


def matrix(dimensions, prime=P):
    """Joint restriction plus frame changes, fixing the first frame."""
    n = count(1)
    rows = []
    for h, d in enumerate(dimensions):
        vectors = [[pow(next(n), 37, prime) for _ in SYM] for _ in range(d)]
        assert nmod_mat(vectors, prime).rank() == d
        change = [row for q in vectors for row in delta(q)]
        assert nmod_mat(change, prime).rank() == 15
        for j, q in enumerate(vectors):
            for i in range(6):
                row = [0] * (60 + 15 * (len(dimensions) - 1))
                row[10 * i:10 * i + 10] = q
                if h:
                    start = 60 + 15 * (h - 1)
                    row[start:start + 15] = change[6 * j + i]
                rows.append(row)
    return nmod_mat(rows, prime)


def certificate(d):
    r = {4: 5, 5: 3}[d]
    joint = matrix([d] * r)
    assert joint.nrows() == joint.ncols() and joint.det() != 0
    return joint.nrows(), int(joint.det())


if __name__ == "__main__":
    for size in (4, 5):
        print(size, certificate(size))
