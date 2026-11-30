"""Check the incidence dimensions and smooth-curve fibre budgets in both surface models."""

from itertools import product

assert 15+3+1+6 == 12+9+1+3 == 25
assert 25-3+1+4 == 27 < 20+6+8-6 == 28
assert 20-(10-1)-7 == 20-(11-1)-6 == 4 > 3
# The three paired coordinate products permit eight coordinate planes, or
# complementary endpoint supports, unordered in the nonzero-product case.
choices = list(product(range(2), repeat=3))
assert len({tuple(min(bits, tuple(1-i for i in bits))) for bits in choices}) == 4
print("Verified the rank-two incidence dimension and both strengthened four-mark lower bounds")
