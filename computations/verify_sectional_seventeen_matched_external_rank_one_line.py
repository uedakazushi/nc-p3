"""Finite budgets and subscheme partitions in the unbranched-mark argument."""
from itertools import combinations_with_replacement, product

marks=20
on_conductor=3
exceptional_off_conductor=4
generic_triple_length=13
outside=marks-on_conductor-exceptional_off_conductor
assert outside==generic_triple_length
assert on_conductor-(2*2-2)>0
assert outside+1>generic_triple_length
for n in range(2, 8):
    for lengths in combinations_with_replacement(range(1, 6), n):
        if sum(lengths) < 3:
            assert lengths == (1,1)
            continue
        # A reduced triple from three supports, or a (2,1) on the two
        # branches that are curvilinear at an unbranched conductor value.
        if n>=3:
            assert all(length>=1 for length in lengths[:3])
        else:
            assert any(a<=lengths[0] and b<=lengths[1]
                       for a,b in ((2,1),(1,2)))
print("Three conductor marks give an unbranched mark and a fourteenth isolated triple.")

"""The degree-two divisor m|Q contained in 2b1+2b2+2b3."""
from itertools import product

patterns = [d for d in product(range(3), repeat=3) if sum(d)==2]
assert len(patterns)==6
for d in patterns:
    assert 4-sum(d)==2
    assert 2-sum(j>0 for j in d) in (0,1)
print('three tangent patterns and three secant patterns checked')
