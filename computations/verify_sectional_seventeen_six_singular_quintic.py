"""Verify the degree and center partitions from the independent intersection bounds."""
from math import gcd
from itertools import combinations_with_replacement
degrees = [d for d in range(1, 6) if 20 <= 5 + (3*d - 2) + 2 + 2]
assert degrees == [5]
assert gcd(degrees[0], 2) == 1 and degrees[0] - 2 == 3
assert 8 - 3 == degrees[0]
partitions = [p for k in range(1,4) for p in combinations_with_replacement(range(1,4),k)
              if sum(p)==3 and max(p)>1]
assert partitions == [(3,), (1,2)]
print("PASS: degree five, degree-one image map, genus budget and two proximity partitions")
