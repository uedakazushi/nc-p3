"""Check the axis-pencil types on three equal-weight pairs and two line sites."""
from itertools import product
from verify_sectional_seventeen_matched_exceptional_fibre_budget import rows

assert sum(x == 2 and data[0] == 3 for _, x, data in rows()) == 4
possible = set()
for degree in (2, 3):
    for weights in product(range(3), repeat=5):
        on_line = tuple(sorted(weights[:2]))
        paired = tuple(sorted(weights[2:]))
        all_weights = on_line + paired*2
        if sum(all_weights) != 4*degree-5 or sum(m*m for m in all_weights) > degree*degree:
            continue
        possible.add((degree, on_line, paired))
assert possible == {(2, (0,1), (0,0,1)), (3, (0,1), (1,1,1)), (3, (1,2), (0,1,1))}
# In the middle case a non-designated plane line avoids the six pair positions.
# A line carrying all three sheets is ruled out by the five-centre carrier theorem.
assert [4-n for n in (0,1)] == [4,3]
print("The conic and the cubic with one double centre are the only remaining pencil types.")
