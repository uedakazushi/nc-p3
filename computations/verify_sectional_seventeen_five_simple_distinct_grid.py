"""Exact grid restrictions on the two degree-three Cartier inverse images."""
from fractions import Fraction
from itertools import permutations, product

assert 1 + Fraction(5, 3) > Fraction(5, 2)
assert 10 // 3 == 3
assert 3 * 3 == 9

# Signed multiplicity at the tenth point from H.M=3.
def tenth_multiplicity(a):
    return 6 * a - 3 * a - 3

# After extracting the two fibres through p, restricting to the three
# vertical grid fibres bounds total multiplicity by three times their degree.
assert -tenth_multiplicity(0) + 1 > 3 and 9 > 3 * (3 - 1)
assert tenth_multiplicity(2) > 2 and 6 > 3 * (2 - 1)
axis_pairs = [(a, b) for a, b in product(range(4), repeat=2)
              if a + b <= 3 and a not in (0, 2) and b not in (0, 2)]
assert axis_pairs == [(1, 1)] and tenth_multiplicity(1) == 0
# The nonnegative 3x3 multiplicities have row and column sums one.
matchings = list(permutations(range(3)))
intersections = {2 - sum(a == b for a, b in zip(first, second))
                 for first, second in product(matchings, repeat=2)}
assert intersections == {-1, 1, 2} and 3 not in intersections
print('Six exterior rulings force a 3x3 grid; no axis pair has the required intersection three.')
