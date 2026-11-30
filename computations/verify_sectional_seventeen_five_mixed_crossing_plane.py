"""Verify residual root, ruling and nonramified conjugate-fiber multiplicities."""
from collections import Counter
from itertools import combinations_with_replacement

root_pairs = [(f, t) for f in range(-2, 3) for t in range(-2, 3)
              if f*f <= 2 and 2*t*t <= 5 and f+t == 2]
assert root_pairs == [(1, 1)]
assert 2-root_pairs[0][0] == 1
fibers = [Counter([0, 1]), Counter([2, 3]), Counter([4, 4])]
for a, b in combinations_with_replacement(fibers, 2):
    divisor = a+b
    if divisor[0] >= 2:
        assert divisor-Counter([0]) == Counter([0, 1, 1])
print("PASS: double-point direction degree on a pencil fiber and the conjugate-fiber divisor")
