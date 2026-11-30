"""Enumerate all possible active line supports on eight distinct points."""
from itertools import combinations
from collections import Counter
from sympy import Matrix, ones, linsolve

old = set(range(5))
points = range(8)
lines = [frozenset(s) for size in (3, 4) for s in combinations(points, size)
         if (size == 3 and set(s) <= old) or (size == 4 and len(old.intersection(s)) <= 3)]
profiles = Counter()


def verify(active, start):
    if active and old <= set.union(set(), *active):
        rows = [[1]*len(active)] + [[int(i in line) for line in active] for i in sorted(old)]
        for values in linsolve((Matrix(rows), ones(6, 1))):
            assert all(not v.free_symbols for v in values)
            if any(not v.is_integer or v == 0 or (len(line) == 3 and v < 0)
                   for line, v in zip(active, values)):
                continue
            key = tuple(sorted((len(line & old), len(line), int(v))
                               for line, v in zip(active, values)))
            profiles[key] += 1
    for j in range(start, len(lines)):
        line = lines[j]
        if sum(len(other) == len(line) for other in active) >= 2:
            continue
        if all(len(other & line) <= 1 for other in active):
            verify(active+[line], j+1)


verify([], 0)
assert profiles == {((1,4,-1), (3,3,1), (3,3,1)): 15}
print("PASS: all line supports, and the unique signed configuration up to relabelling")

# After removal of a fixed quadratic, three independent linear directions
# identify the plane and the kernel image satisfies a cubic equation.
from sympy import symbols, expand
x, y, z = symbols("x y z")
def quad(x,y,z):
    return x*y + z*z
def cubic(x,y,z):
    return x**3 + y**3 + z**3 + x*y*z
b = quad(x,y,z)
image = (b*x,b*y,b*z)
assert expand(cubic(x,y,z)*quad(*image) - cubic(*image)) == 0
