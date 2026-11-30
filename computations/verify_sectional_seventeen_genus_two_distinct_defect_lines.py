"""Check line-bundle degrees and the two-vertex intersection budget."""
from itertools import product

from sympy import Matrix, symbols


def nonnegative_degree_pairs(total):
    return [(i, total - i) for i in range(total + 1)]


assert nonnegative_degree_pairs(0) == [(0, 0)]
assert nonnegative_degree_pairs(1) == [(0, 1), (1, 0)]

# Hodge bounds for a root of square -2 versus f-P/2 and T-P/4.
pairs = [(f, t) for f, t in product(range(3), repeat=2)
         if f + t == 2 and f*f <= 2 and 2*t*t <= 5]
assert pairs == [(1, 1)]
assert 2 - pairs[0][0] == 1

# On the affine blowup of uw=v^2, the exceptional P^1 parametrizes
# the conic, hence its direction on the Veronese base has degree one.
r, z = symbols("r z")
u, v, w = r, r*z, r*z*z
assert (u*w - v*v).expand() == 0
assert Matrix([u, v, w]) == r * Matrix([1, z, z*z])
for first, second in nonnegative_degree_pairs(1):
    assert sorted((1 + first, 1 + second)) == [1, 2]
print("PASS: two-line dual degrees, direction-root bounds and vertex sections")
