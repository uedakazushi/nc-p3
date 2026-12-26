"""Enumerate the seven-point classes over two rank-one limiting Pryms over Q."""
from fractions import Fraction
from itertools import combinations, permutations
from math import prod

A = tuple(map(Fraction, (0, 1, 19, 211)))
B = tuple(map(Fraction, (0, 1, 137, 1009)))


def affine_key(points):
    """Every affine identification between rational four-sets is rational."""
    x, y, z, t = sorted(points)
    assert x < y < z < t
    return min(((y-x)/(t-x), (z-x)/(t-x)), ((t-z)/(t-x), (t-y)/(t-x)))


def det(rows):
    total = 0
    for p in permutations(range(len(rows))):
        sign = (-1)**sum(i > j for i, j in combinations(p, 2))
        total += sign * prod(r[i] for i, r in zip(p, rows))
    return total


def configuration(grid, pair):
    """Use the pole of the diagonal involution as the second marked point."""
    x, y, z, t = grid
    s = (x*t-y*z)/(x+t-y-z)
    u, a, m, b, c = ((i-s)/(x-s) for i in (y, z, t, *pair))
    assert m == a*u
    assert len({0, 1, a, u, m, b, c, m/b, m/c}) == 9
    finite = ((0, 0), (1, 1), (a, a), (b, c), (b/u, c/u))
    assert len(set(i for i, j in finite)) == len(set(j for i, j in finite)) == 5
    triples = [p for p in combinations(range(5), 3)
               if not det([(*finite[k], 1) for k in p])]
    assert triples == [(0, 1, 2), (0, 3, 4)]
    assert det([(1, i, j, i*j) for i, j in finite[1:]])
    return a, u, b, c


def orbit(point):
    """The two choices of axes, two row orders, two column orders and transpose."""
    a, u, b, c = point
    choices = set()
    for r, t, v, w in (point, (1/u, 1/a, 1/b, 1/c)):
        for i, j in ((r, t), (1, t), (r, 1), (1, 1)):
            scale = r*t/(i*j)
            for p, q in ((v, w), (w, v)):
                choices.add((i*i/r, j*j/t, p/scale, q/scale))
    return choices


def four_keys(point):
    a, u, b, c = point
    return [affine_key((b, c, 1, u)), affine_key((b, c, a, a*u)),
            affine_key((1/b, 1/c, 1, 1/a)), affine_key((1/b, 1/c, 1/u, 1/(a*u)))]


def opposite(first, second):
    for p, q in combinations(first, 2):
        x, y = [z for z in first if z not in (p, q)]
        for r, t in permutations(second, 2):
            others = [p+(z-r)*(q-p)/(t-r) for z in second if z not in (r, t)]
            for v, w in permutations(others):
                yield configuration((x, y, v, w), (p, q))


def adjacent(first, second):
    for i, v0 in permutations(first, 2):
        v = v0-i
        p, q = [z-i for z in first if z not in (i, v0)]
        for j, w0, r0, t0 in permutations(second):
            w, r, t = w0-j, r0-j, t0-j
            rows = [(v, w, 1), (p, r, 1), (q, t, 1)]
            den = det(rows)
            h, s, g = (det([row[:k]+(row[0]*row[1],)+row[k+1:]
                            for row in rows])/den for k in range(3))
            scale = s/h
            f = g*scale
            assert s*s + f and scale
            for x, y, _ in rows:
                assert (s*x+f)/(x-s) == scale*y
            yield configuration((0, v, scale*w, -f/s), (p, q))


def check():
    keys = {affine_key(A), affine_key(B)}
    assert len(keys) == 2
    assert all(x+y != 1 for x, y in keys)
    seen, counts = set(), []
    for method in (opposite, adjacent):
        count = 0
        for point in method(A, B):
            extensions = four_keys(point)
            assert len(set(extensions)) == 4 and keys <= set(extensions)
            choices = orbit(point)
            assert len(choices) == 16
            assert min(choices) not in seen
            seen.add(min(choices))
            count += 1
        counts.append(count)
    return (*counts, len(seen))


if __name__ == "__main__":
    print(check())
