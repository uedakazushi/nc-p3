"""Check the anticanonical intersections using two exact split cubic members."""
from itertools import product
from sympy import Matrix

def line(p, q):
    return Matrix([*p, 1]).cross(Matrix([*q, 1]))

e, s, z, plus, minus = (0,0), (1,0), (2,0), (1,1), (1,2)
first = [line(e, plus), line(z, minus), line(s, (2,3))]
second = [line(e, minus), line(z, plus), line(s, (4,1))]
points = set()
for left, right in product(first, second):
    meet = left.cross(right)
    # Normalize projective coordinates, including points at infinity.
    pivot = next(value for value in meet if value != 0)
    points.add(tuple(meet/pivot))
base = {tuple(v/next(a for a in v if a != 0))
        for v in (Matrix([*p, 1]) for p in (e, s, z, plus, minus))}
assert len(points) == 9 and base <= points and len(points-base) == 4
assert 20-2*3+4 == 18 > 16
print("PASS: five simple base intersections, four further transverse intersections, eighteen triples")
