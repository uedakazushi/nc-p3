"""Verify the plane-pencil mark and section-degree bounds."""
from itertools import product

degrees = [d for d in range(1, 5) if 2*d <= 8-4]
assert degrees == [1, 2]
exception_counts = {d: 3 + 3*(5-d) + 2 for d in degrees}
assert exception_counts == {1: 17, 2: 14}
assert all(20 - excluded > 0 for excluded in exception_counts.values())
contracted = [(t, through_b) for t, through_b in product(range(2), repeat=2)
              if 1 + t - through_b == 0]
assert contracted == [(0, 1)]
print("PASS: relative fibre lengths, twenty-mark counts and the contracted section")

# At a ramphoid cusp the conductor order four on the new exceptional
# would force multiplicity five before removing the basepoint.
multiplicity_at_b = 4 + 1
residual_local_order = multiplicity_at_b - 1
residual_intersection_with_section = 1 - (-2)
assert residual_local_order > residual_intersection_with_section
print("PASS: cusp conductor order exceeds the residual section intersection")
