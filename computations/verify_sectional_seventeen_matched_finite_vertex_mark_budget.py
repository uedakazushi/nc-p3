"""Count marked-point budgets of the retained finite-vertex profiles."""
from collections import Counter
from verify_sectional_seventeen_matched_finite_vertex_profiles import census

histogram = Counter()
for x, profile, _ in census()[1]:
    exterior_budget = int(x == 2) + sum(t > 0 and v == 0 for t,v in profile[1:])
    histogram[x,exterior_budget] += 1
assert [histogram[2,n] for n in range(5)] == [0,0,4,6,4]
assert [histogram[3,n] for n in range(5)] == [2,6,3,0,0]
assert sum(n for (x,b),n in histogram.items() if b+2 >= 3) == 23
print("Marked finite-vertex profile histogram verified.")
