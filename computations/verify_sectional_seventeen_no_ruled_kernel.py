"""Check pencil bounds and collision costs for rational quartic cones."""
from fractions import Fraction
from itertools import combinations
from math import comb


def partitions(total, upper):
    if total == 0:
        yield ()
    for part in range(1, min(total, upper) + 1):
        for rest in partitions(total-part, part):
            yield (part,) + rest


def check_profiles(profile, weights=()):
    if profile:
        e = profile[0]
        for k in range(e+1):
            check_profiles(profile[1:], weights + (Fraction(k,e),)*e)
    elif sum(weights) >= 3:
        cost = sum(sum(sorted(t)[:2]) for t in combinations(weights,3))
        assert cost >= 2+3*(len(weights)-3)


for b in (3,4,5):
    degree = comb(b-1,2)*(8-b) - (b-1)*(b-2) + comb(b,3)
    assert degree == {3:4,4:10,5:16}[b]
    for profile in partitions(b,b):
        check_profiles(profile)
    assert 3+(3*degree if b == 3 else degree) < 20
assert [m for m in range(2,7,2) if m <= 1+m//2] == [2]
print("PASS: rational pencil degrees and every ramification and common-line multiplicity profile")
