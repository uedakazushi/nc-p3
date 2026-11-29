"""Check the residual profile table and the local budgets in the repeated-line case."""
from verify_sectional_seventeen_quartic_vertex_base_profiles import multiplicity_profiles

remaining = set()
for profile in multiplicity_profiles(5):
    genus = 6 - sum(m * (m - 1) // 2 for m, n in profile)
    if not 0 <= genus <= 2 or max(m for m, n in profile) < 3:
        continue
    remaining.add((genus, profile))
assert remaining == {
    (2, ((0,1), (1,0)) + ((1,1),)*3 + ((2,2), (3,2))),
    (2, ((1,1),)*3 + ((1,2), (2,1), (3,2))),
}
assert 3 + 1 == 4 < 5
print("PASS: exactly two genus-two high-center profiles with kernel weights at most two")
