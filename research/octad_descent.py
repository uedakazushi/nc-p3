"""Exact E7 descent test for systems of four-subset walls.

Run using Python 3 and NumPy. All calculations are integral or rational.
"""
from fractions import Fraction
from itertools import combinations, permutations, product

import numpy as np

# R has twice the half roots as rows.
X = np.array([[i in s for i in range(8)] for s in combinations(range(8), 4)],
             dtype=np.int64)
R = 2 * X - 1
INTER = X @ X.T


def families():
    lookup = np.zeros(256, dtype=np.uint8)
    lookup[X @ 2**np.arange(8)] = np.arange(70)
    action = lookup[(2**np.array(list(permutations(range(8))))) @ X.T]

    def canonical(f):
        images = action[:, f]
        rows = np.sort(images[(images == 0).any(axis=1)], axis=1)
        return min(map(tuple, rows.tolist()))

    level = {()}
    while level:
        yield sorted(level)
        level = {canonical(f + (i,)) for f in level for i in range(70)
                 if all(1 <= INTER[i, j] <= 2 for j in f)}


def independent(f):
    gram = [[int(INTER[i, j]) - 2 for j in f] for i in f]
    while gram:
        x = gram[0][0]
        if not x:
            return False
        gram = [[x*y - r[0]*z for y, z in zip(r[1:], gram[0][1:])]
                for r in gram[1:]]
    return True


def positive_combination(cols, v):
    """Find x >= 0 with sum x_j cols[j] = v using Phase I and Bland's rule."""
    n, m = len(cols), len(v)
    basis = list(range(n, n+m))
    rows = []
    for i, b in enumerate(v):
        c = 1 if b >= 0 else -1
        rows.append([c * u[i] for u in cols] +
                    [int(i == j) for j in range(m)] + [c*b])
    obj = [sum(row[j] for row in rows) - int(n <= j < n+m)
           for j in range(n+m+1)]
    denom = 1
    while obj[-1]:
        j = next(j for j in range(n+m) if obj[j] > 0)
        i = min((Fraction(r[-1], r[j]), basis[i], i)
                for i, r in enumerate(rows) if r[j] > 0)[2]
        pivot, p = rows[i], rows[i][j]

        def eliminate(row):
            return [(p*y - row[j]*z)//denom for y, z in zip(row, pivot)]

        obj = eliminate(obj)
        rows = [eliminate(row) if a != i else pivot for a, row in enumerate(rows)]
        basis[i], denom = j, p
    weights = [0]*n
    for b, row in zip(basis, rows):
        if b < n:
            weights[b] = row[-1]
    assert min(weights) >= 0 and denom > 0
    assert [sum(w*u[i] for w, u in zip(weights, cols))
            for i in range(m)] == [denom*a for a in v]


def certificate(f, moves):
    # t.a >= 0 for each wall. If no descent, t.b <= 1 on available moves.
    # Express ±(8 e_i - 1) as a nonnegative sum of -2a and 2b,
    # with total coefficients on 2b at most 7 (the last column is slack).
    cols = [u[:7] + [0] for u in (-R[list(f)]).tolist()]
    cols += [u[:7] + [1] for u in moves.tolist()] + [[0]*7 + [1]]
    # The omitted eighth coordinate is fixed by sum zero.
    for sign in (1, -1):
        for i in range(8):
            v = [sign*(8*int(j == i)-1) for j in range(7)]
            positive_combination(cols, v+[7])
    # Thus 8 |t_i| <= 14 for every i.


def small_vectors():
    # Twice the nonzero t in E7 with |t_i| <= 7/4.
    # The orbit of zero satisfies t^2/2 == 2t_1 (mod 2).
    return np.array([t for values in [(-3, -1, 1, 3), (-2, 0, 2)]
                     for t in product(values, repeat=8)
                     if sum(t) == 0 and (sum(u*u for u in t) - 8*t[0]) % 16 == 0
                     and any(t)])


# Only these eleven systems fail strict descent. Entries (c,u) certify
# sum c_i beta_i = 0, and u=2t exhibits failure even of positive pairing.
EXCEPTIONS = {
    (0,9,20,28,43,47): ((0,0,1,1,1,1), (2,-2,0,0,0,0,-2,2)),
    (0,9,20,28,43,67): ((1,1,1,1,2,2), (2,-2,0,0,0,0,-2,2)),
    (0,9,20,50,64,66): ((1,1,1,1,1,1), (3,-1,-1,-1,-1,-1,-1,3)),
    (0,9,14,20,23,47,48): ((0,0,0,1,1,1,1), (2,-2,-2,2,0,0,0,0)),
    (0,9,14,20,23,47,58): ((0,1,1,1,1,2,2), (-2,2,2,-2,0,0,0,0)),
    (0,9,14,20,57,64,65): ((1,1,1,0,1,1,1), (3,-3,-1,1,-1,1,-1,1)),
    (0,9,20,28,42,50,59): ((0,1,1,0,0,1,1), (2,0,0,-2,-2,0,0,2)),
    (0,9,20,28,42,50,62): ((1,1,1,1,0,2,2), (-2,0,0,2,2,0,0,-2)),
    (0,9,20,28,43,50,57): ((0,1,1,1,1,1,1), (3,-1,-1,-1,-1,-1,-1,3)),
    (0,9,20,28,43,50,66): ((1,1,3,1,2,2,2), (-3,1,1,1,1,1,1,-3)),
    (0,9,14,20,29,57,64,65): ((1,1,1,0,0,1,1,1), (3,-3,1,-1,1,-1,1,-1)),
}


def main():
    small = small_vectors()
    assert len(small) == 5446
    counts = []
    periods = []
    ranks = []
    for level in families():
        count = indep = 0
        for f in level:
            indep += int(independent(f))
            moves = R[(INTER[:, list(f)] >= 2).all(axis=1)]
            if f in EXCEPTIONS:
                c, u = EXCEPTIONS[f]
                assert min(c) >= 0 and sum(c) % 2 == 0
                assert (np.array(c) @ R[list(f)] == 0).all()
                assert (small == u).all(axis=1).any()
                assert (R[list(f)] @ u >= 0).all()
                assert (moves @ u <= 0).all()
                # q is the dimension of the span of the wall roots.
                q = max(n for n in range(len(f)+1)
                        for sub in combinations(f, n) if independent(sub))
                ranks.append((sum(c)//2, q))
                periods.append(sum(c)//2)
                continue
            certificate(f, moves)
            relevant = small[(small @ R[list(f)].T >= 0).all(axis=1)]
            assert (relevant @ moves.T > 4).any(axis=1).all()
            count += 1
        print(len(level[0]), len(level), indep, count)
        counts.append((len(level), indep, count))
    assert tuple(np.sum(counts, axis=0)) == (128, 90, 117)
    assert sorted(periods) == [2]*3 + [3]*4 + [4]*3 + [6]
    assert sorted(ranks) == [(2,5),(2,6),(2,6),(3,5),(3,6),(3,6),
                             (3,7),(4,5),(4,6),(4,6),(6,6)]
    print("exceptional (m, rank) pairs:", sorted(ranks))
    print("PASS: strict descent for 117 systems, 11 exceptions checked")


if __name__ == "__main__":
    main()
