"""Rank certificate for the central PBW parameter space, over Q."""
from itertools import product
from sympy import SparseMatrix

t = 3
letters = range(3)
pairs = list(product(range(4), repeat=2))


def rotate(q):
    return q[1:] + q[:1]


def column(i, pair):
    v = [0]*256
    for w, s in (((t, i), 1), ((i, t), -1)):
        for a, b, c, d in [w+pair, pair+w]:
            v[64*a+16*b+4*c+d] += s
    return v


def verify():
    columns = {(i, p): column(i, p) for i in letters for p in pairs}
    A = SparseMatrix(list(columns.values())).T
    R = SparseMatrix(256, 256, {
        (64*a+16*b+4*c+d, 64*b+16*c+4*d+a): 1
        for a, b, c, d in product(range(4), repeat=4)})
    assert A.rank() == 45 and (A+R*A).rank() == 25
    words = list(product(letters, repeat=3))
    necklaces = {tuple(sorted({q, rotate(q), rotate(rotate(q))})) for q in words}
    assert len(necklaces) == 11
    generators = [[(i, (j, k)) for i, j, k in orbit] for orbit in sorted(necklaces)]
    for i in letters:
        for j in range(i, 3):
            generators.append([(a, p) for a, b in sorted({(i, j), (j, i)})
                               for p in [(t, b), (b, t)]])
        generators.append([(i, (t, t))])
    B = SparseMatrix([[sum(columns[c][n] for c in g) for n in range(256)]
                      for g in generators]).T
    assert B.rank() == 20 and not (B+R*B).todok()
    print("symmetric image 45, rotation constraint 25, basis 11 + 6 + 3")


if __name__ == "__main__":
    verify()
