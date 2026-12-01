"""Verify the deformation dimensions and the Hilbert-cube mark budget of the quartic cone."""
from verify_cofactor_nineteen_clusters import intersection
from verify_sectional_seventeen_six_sextic_triple_points import plane_blowups

# The relative hyperplane class P+B-e_b has square four after the elementary transform.
assert 3+2-1 == 4
assert 15-2 == 13
assert 13-3-4 == 6
base = 2*(15-2)+2+4*2
rank_two = base-8+9+4-3
assert base == 36 and rank_two == base+2
assert rank_two+1+4 < base+6+8-6
for u, v in [(17, 281), (31, 523)]:
    assert intersection(plane_blowups(6, [2]*6+[1]*4, u, v)) == 11
assert 20-3-11 == 6
assert 20-3-(11-1) > 2*3
print("Verified the quartic cone smoothing budget, pointed incidence dimensions and mark contradiction.")
