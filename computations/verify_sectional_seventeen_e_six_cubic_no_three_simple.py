"""Enumerate irreducible plane cut degree obstructions in the E6 flex clusters."""
from itertools import combinations_with_replacement, product


def multis(size,degree):
    for seq in combinations_with_replacement(range(degree+1),size):
        yield seq[::-1]


for profile in (8,7,5):
    for degree in (2,3,4):
        candidates = []
        for first in multis(profile,degree):
            for outer in product(range(degree+1),repeat=8-profile):
                values = first+outer
                if sum(x*(x-1) for x in values) > (degree-1)*(degree-2):
                    continue
                if sum(first[:3])+(sum(outer) if profile==7 else 0)>degree:
                    continue
                if profile==5 and first[0]+sum(outer)>degree:
                    continue
                if 4*degree-sum(values)<=3:
                    candidates.append(values)
        assert not candidates, (profile,degree,candidates)
assert 3+3+2+12==20 and 6+2+11<20
print("All degree 2 to 4 multiplicity vectors excluded in the three E6 plane-cut configurations.")
