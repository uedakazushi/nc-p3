"""Separate 720 Gale and 10800 (1,1)-pencil outputs by exact specialization."""
from itertools import combinations, permutations
from functools import cache

P = 1000000007
FIRST = (2, 7, 23, 59, 151, 373)
SECOND = (5, 17, 41, 113, 307, 797)
INDICES = tuple(range(6))
PAIRS = tuple(combinations(INDICES, 2))
QUADS = tuple(combinations(INDICES, 4))


def bracket(u, v):
    return (u[0]*v[1]-u[1]*v[0]) % P


def invariant(pts):
    """Sorted values of j/256 on the fifteen four-element subsets."""
    b = {(i, j): bracket(pts[i], pts[j]) for i, j in PAIRS}
    assert all(b.values())
    values = []
    for i, j, k, l in QUADS:
        x = b[i, j]*b[k, l] % P
        y = b[i, k]*b[j, l] % P
        h = (x*x-x*y+y*y) % P
        e = x*y*(x-y) % P
        values.append(pow(h, 3, P)*pow(e*e, -1, P) % P)
    return tuple(sorted(values))


def gale(a, b):
    """Eliminate the first four columns in the matrix of the six points."""
    rows = [list(row) for row in [(1,)*6, a, b, [x*y % P for x, y in zip(a, b)]]]
    for i in range(4):
        pivot = next(j for j in range(i, 4) if rows[j][i] % P)
        rows[i], rows[pivot] = rows[pivot], rows[i]
        scale = pow(rows[i][i], -1, P)
        rows[i] = [x*scale % P for x in rows[i]]
        for j in range(4):
            if j != i:
                rows[j] = [(x-rows[j][i]*y) % P for x, y in zip(rows[j], rows[i])]
    return [(-row[4] % P, -row[5] % P) for row in rows]+[(1, 0), (0, 1)]


def pencil(a, b, i, j):
    """Send i,j to zero and infinity on both axes and take the quotient."""
    return [(0, 1), (1, 0)]+[
        ((a[l]-a[i])*(b[l]-b[j]) % P, (a[l]-a[j])*(b[l]-b[i]) % P)
        for l in INDICES if l not in (i, j)]


@cache
def separate():
    dependent, independent = set(), set()
    for b in permutations(SECOND):
        dependent.add(invariant(gale(FIRST, b)))
        for i, j in PAIRS:
            independent.add(invariant(pencil(FIRST, b, i, j)))
    return len(dependent), len(independent), len(dependent | independent)


if __name__ == '__main__':
    print('dependent, independent, combined:', separate())
