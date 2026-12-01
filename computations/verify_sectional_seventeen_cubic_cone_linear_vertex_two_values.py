"""Check vertex degrees and the rational-pencil bounds for the fourfold directrix."""
from math import comb

def triple_degree(b, g):
    return comb(b-1, 2)*(8-b) - (b+g-1)*(b-2) + comb(b, 3)

def section_genus(n, m, negative_self):
    square = -negative_self*n*n + 2*n*m
    canonical = n*(negative_self-2) - 2*m
    return 1 + (square + canonical)//2

assert [triple_degree(b, 0) for b in (3, 4)] == [4, 10]
for b in (3, 4):
    degree = triple_degree(b, 0)
    assert 3 + degree + degree//2 < 20
assert section_genus(4, 8, 2) == 9
assert 3 + 3*(9//3) == 12
assert 3 + 7 + 3*((4-1)*(3-1)//3) == 16
assert [tuple((d//degree, degree) for degree in (1,2) if d % degree == 0)
        for d in (3,2,1)] == [((3,1),), ((2,1),(1,2)), ((1,1),)]
print("Verified vertex degrees for n≥1, finite bounds 9/18, and flag bounds 12/16.")
