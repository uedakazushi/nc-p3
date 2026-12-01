"""Check the quartic triple incidence and the special residual-cone count."""
from itertools import product

# c(E_4)=(1-z)^(-2), c(E_0)=(1-z)^2 on Sym^3(P^1).
fourth = (1, 2, 3, 4)
zeroth = (1, -2, 1, 0)
intersection = sum(fourth[i] * zeroth[3-i] * 2**i for i in range(4))
assert intersection == 12
assert intersection - 2 == 10
for delta, distinct, full, exterior in product(range(7), range(7), range(7), range(3)):
    if exterior <= full <= distinct <= delta:
        assert 8 - delta - full + 3 * exterior + distinct - full <= 10
for residual_roots in range(7):
    for full in range(min(2, residual_roots) + 1):
        assert residual_roots - full + 3*full <= 10

# If the unrestricted twelve isolated marks suffice, all five exceptional
# points outside the conductor line must be distinct marked points.
for bad_count, vertex_is_new, line_marks in product(range(5), range(2), range(4)):
    if line_marks + bad_count + vertex_is_new + intersection >= 20:
        assert (bad_count, vertex_is_new, line_marks) == (4, 1, 3)
assert 3 + 4 + 1 + (intersection - 2) < 20
print("Quartic intersection 12, pinned or residual-curve bound 10; only the saturated exception needs checking.")
