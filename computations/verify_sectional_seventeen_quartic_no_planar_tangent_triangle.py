"""Check the numerical hypotheses used at the transverse triangle vertex."""
from verify_sectional_seventeen_quartic_vertex_base_profiles import multiplicity_profiles

count = 0
for profile in multiplicity_profiles(5):
    genus = 6 - sum(m * (m - 1) // 2 for m, n in profile)
    if not (0 <= genus <= 3 and max(m for m, n in profile) >= 3):
        continue
    assert profile.count((3, 2)) == 1
    assert sum(m < n for m, n in profile) == 1
    assert all(n > 0 or m == 1 for m, n in profile)
    assert sum(n == 0 for m, n in profile) <= 1
    count += 1
assert count == 3
print("PASS: all three triangle profiles have one deficit and at most one input-only simple blowup")

from itertools import combinations_with_replacement


def input_only_centers(square_budget, lower=1):
    if square_budget == 0:
        yield ()
    for m in range(lower, 5):
        if m * m <= square_budget:
            for rest in input_only_centers(square_budget - m*m, m):
                yield ((m, 0),) + rest


triple_kernel = set()
for m_at_vertex in range(5):
    for other in combinations_with_replacement(range(5), 3):
        if 3*m_at_vertex + sum(other) != 13:
            continue
        remaining = 17 - m_at_vertex**2 - sum(m*m for m in other)
        for extra in input_only_centers(remaining):
            p = tuple(sorted(((m_at_vertex, 3),) + tuple((m, 1) for m in other) + extra))
            g = 6 - sum(m*(m-1)//2 for m, n in p)
            if 0 <= g <= 3 and max(m for m, n in p) >= 3:
                triple_kernel.add((g, p))
assert triple_kernel == {
    (0, ((0,1), (0,1), (1,1), (4,3))),
    (1, ((0,1), (2,1), (2,1), (3,3))),
    (2, ((1,0), (1,0), (1,1), (1,1), (2,1), (3,3))),
}
print("PASS: three concurrent triple-kernel profiles, with normalization genera 0, 1 and 2")
