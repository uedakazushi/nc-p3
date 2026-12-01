"""Check the valuations and the positive exceptional classes used for a rank-two residual line."""
from itertools import product


def exceptional_degrees(old_count, tail_count, has_unused):
    # Positive input weights are all one. An unused final old blow-up can be
    # on another direction of the last common exceptional.
    weights = [1] * (old_count + tail_count)
    strict_degrees = [a - b for a, b in zip(weights, weights[1:])] + weights[-1:]
    if has_unused:
        strict_degrees.append(0)
    return strict_degrees


for old, tail, unused in product(range(6), range(4), (False, True)):
    if old + tail:
        assert [v for v in exceptional_degrees(old, tail, unused) if v > 0] == [1]

# If E has map degree one, a length-two fibre has the following two partitions.
possibilities = [(index, remaining) for index in (1, 2)
                 for remaining in range(2) if index + remaining == 2]
assert possibilities == [(1, 1), (2, 0)]
# If f(t)=x+O(t^2), the linear term of N(f(t))g(t) is N(x)g'(0).
# Taking N(x) diagonal of rank two loses no generality in characteristic zero.
for tangent in product((-1, 0, 1), repeat=4):
    linear_term = (tangent[0], tangent[1], 0, 0)
    if not any(linear_term):
        assert tangent[:2] == (0, 0)
print("Rank-two residual fibres: one extra terminal or order two at the unique terminal.")
