"""Check the equality case and the possible increments of a square-minus-two chain."""
from itertools import combinations_with_replacement
from verify_sectional_seventeen_quartic_crepant_fixed_point import possible

assert {h for _, ms, h in possible if ms == (1,1)} == {3,4}
assert (4**2, 2*(18-10)) == (16,16)
for length in range(1, 10):
    for increments in combinations_with_replacement((-1,0,1), length+1):
        if sum(increments)==0 and sum(d*d for d in increments)==2:
            assert increments.count(-1) == increments.count(1) == 1
print("PASS: equality of the Hodge bound and the two unit increments of a square-minus-two chain")
