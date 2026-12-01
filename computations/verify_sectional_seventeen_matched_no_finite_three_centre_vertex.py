"""Divisors, splitting and excess for the two integral trigonal conics."""
from collections import Counter
from itertools import combinations_with_replacement

# The residual two v-zeros may coincide with each other or with the common
# tangent flag V. The extra u-zero can be at E on Q1, and is at B on Q2.
for i in (1, 2):
    base_u = Counter("EUU" if i == 1 else "CBB")
    for extra_u in (("E", "a") if i == 1 else ("B",)):
        u = base_u + Counter(extra_u)
        for extra_v in combinations_with_replacement(("V", "b", "c"), 2):
            v = Counter("VV") + Counter(extra_v)
            assert not (u.keys() & v.keys())
            base = base_u + Counter("VV")
            fibre = u + v - base
            assert sum(fibre.values()) == 3
            assert sum((u & fibre).values()) == 1
            assert sum((v & fibre).values()) == 2

# h^0(W(-1)), h^0(W(-2)), and Euler degree pin down the splitting even
# allowing negative summands.  The maximum is 1 and the sum is 2.
splits = [s for s in combinations_with_replacement(range(-3, 4), 3)
          if sum(s) == 2 and sum(max(d, 0) for d in s) == 2
          and sum(max(d-1, 0) for d in s) == 0]
assert splits == [(0, 1, 1)]
assert 4 % 3
canonical_degree = -3*2+5
chi = 1
tautological_degree = chi-3+3
incidence_degree = 3*tautological_degree+3
normal_degree = -canonical_degree+4-2
assert (incidence_degree, normal_degree) == (6, 3)
axis_minimum = min(incidence_degree-normal_degree-tau for tau in (0, 1))
assert axis_minimum == 2 and 11+2*axis_minimum == 15 > 13
print("Verified length-three fibres, splitting (0,1,1), and the 15 versus 13 contradiction.")
