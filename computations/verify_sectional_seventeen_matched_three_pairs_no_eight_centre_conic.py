"""Verify the conic-axis support with three exterior two-position pairs."""
from itertools import product
rows = []
for degree in range(3):
    for pair_weights in product(range(degree+1), repeat=3):
        for line_weights in product(range(degree+1), repeat=2):
            weights = line_weights + sum(((m,m) for m in pair_weights), ())
            if sum(weights) == 4*degree-5 and sum(m*m for m in weights) <= degree**2:
                rows.append((degree, tuple(sorted(pair_weights)), tuple(sorted(line_weights))))
assert set(rows) == {(2, (0,0,1), (0,1))} and len(rows) == 6
print('An eight-centre conic forces the exterior prior of one used pair into G.')
