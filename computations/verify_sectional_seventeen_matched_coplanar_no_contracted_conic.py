"""Coplanar mark budget and the three plane line factors in the conic case."""
from itertools import product
from pathlib import Path
import runpy

rows = runpy.run_path(str(Path('computations/verify_sectional_seventeen_matched_exceptional_fibre_budget.py')))['rows']
coplanar_without_conic = []
for profile, x, (k, _, upper) in rows():
    if 6 + 11 + k < 20:
        continue
    assert x == 2 and k == 3 and upper == 4
    assert all(t == 1 and v == 0 for t, v in profile[1:] if t)
    coplanar_without_conic.append(profile)
assert len(coplanar_without_conic) == 4

for degrees in product((2, 3), repeat=3):
    if sum(degrees) > 6:
        continue
    assert degrees == (2,2,2)
    for axes in product((0,1), repeat=3):
        assert sum(d for i,d in zip(axes,degrees) if i == 0) != 3
print('Four coplanar numerical profiles and impossibility of two odd axis coefficients verified.')
# Allocation of paired base points to distinct residual plane factors.
for plane_degrees in [(1,1,1), (2,1)]:
    possible = set()
    for pairs in product(range(4), repeat=len(plane_degrees)):
        if sum(pairs) != 3:
            continue
        for on_line in product(*(range(d+1) for d in plane_degrees)):
            H = [4*d-2*k-s for d,k,s in zip(plane_degrees,pairs,on_line)]
            if any(h < 0 or h > 3 or (d == 1 and h == 3)
                   for d,h in zip(plane_degrees,H)):
                continue
            if any(d == 1 and k == 0 for d,k in zip(plane_degrees,pairs)):
                continue
            possible.add(pairs)
    assert possible == ({(1,1,1)} if len(plane_degrees) == 3 else {(2,1)})
