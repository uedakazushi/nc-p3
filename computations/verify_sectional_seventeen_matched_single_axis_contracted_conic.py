"""Check the parity of the eight-centre conic against all three axis pencils."""
from collections import Counter

from verify_sectional_seventeen_matched_exceptional_fibre_budget import rows


def intersection(left, right):
    return left[0] * right[0] - sum(a*b for a, b in zip(left[1:], right[1:]))


H = (4,) + (1,)*8
Q = (2,) + (1,)*8
pencils = [(2, 1,1,1,0,0,0,0,0), (3, 1,1,1,1,1,1,1,0),
           (3, 2,1,1,1,1,1,0,0)]
for F in pencils:
    G = tuple(h-f for h, f in zip(H, F))
    assert intersection(H, G) == 3
    assert intersection(H, G) - intersection(Q, G) == 2*G[0]
    assert intersection(Q, G) % 2 == 1
counts = Counter((x, data[0]) for _, x, data in rows())
assert {(x,k): n for (x,k),n in counts.items() if k >= 2} == {
    (2,2): 7, (2,3): 4, (3,2): 4, (4,2): 4}
print("The eight-centre conic intersects every axis fixed divisor oddly. The exterior capacity is k.")
