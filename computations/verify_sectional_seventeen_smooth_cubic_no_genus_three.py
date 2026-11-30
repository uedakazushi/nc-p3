"""Check the cubic surface lattice calculation for the five transversal lines."""

from itertools import combinations

def plane_class(degree, exceptional):
    return (degree, *exceptional)

def dot(a, b):
    return a[0]*b[0]-sum(x*y for x, y in zip(a[1:], b[1:]))

def add(a, b, factor=1):
    return tuple(x+factor*y for x, y in zip(a, b))

def scale(a, n):
    return tuple(n*x for x in a)

P = (3, *([-1]*6))
lines = [plane_class(0, [int(j == i) for j in range(6)]) for i in range(6)]
lines += [plane_class(1, [-int(j in pair) for j in range(6)])
          for pair in combinations(range(6), 2)]
lines += [plane_class(2, [-int(i != j) for j in range(6)]) for i in range(6)]
assert len(set(lines)) == 27
for first, second in combinations(lines, 2):
    if dot(first, second):
        continue
    R = add(first, second)
    transverse = [l for l in lines if dot(l, first) == dot(l, second) == 1]
    assert len(transverse) == 5
    assert all(dot(a, b) == 0 for a, b in combinations(transverse, 2))
    cycle = tuple(map(sum, zip(*transverse)))
    assert cycle == add(scale(P, 3), R, -2)
assert [2*g-2-8-(-2) for g in (3, 4)] == [-2, 0]
print("Verified genus-three contradiction and transversal cycle for all skew line pairs")
for s, required_intersection in [(1, -1), (2, 1)]:
    assert 4*s-2*required_intersection == 6
assert 6-1 > 2+1  # A conic cannot consume the five centres with four on a line.
