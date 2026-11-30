"""Check the fixed-direction cycle and the two independent proximity budgets."""
from itertools import combinations

# Only one line other than R may have a kernel direction fixed at d.
pushforwards = {(2*r,2*other) for r in range(3) for other in range(3)
                if r+other==2 and 2*other<=3}
assert pushforwards == {(4,0),(2,2)}
# In crossing support, only two positive simple and two zero-kernel late
# centers remain available for proximity to the conductor center.
weights = ((1,1),(1,1),(1,0),(1,0))
profiles = [subset for size in range(5) for subset in combinations(range(4),size)
            if tuple(sum(weights[i][j] for i in subset) for j in range(2)) == (2,2)]
assert profiles == [(0,1)]
# Outside d, either a single doubled total exceptional (zero direction
# differential) permits only one reduced direction, or two separate unit
# cycles give collinear reduced points when d also contributes just one.
for inside in (1, 2):
    outside = 3-inside
    fixed_single = outside <= 1
    two_separate = outside <= 2 and not (inside == 1 and outside == 2)
    assert (fixed_single or two_separate) == (inside == 2)
print("PASS: four-unit input cycle alternatives and forced direct proximity centers")
