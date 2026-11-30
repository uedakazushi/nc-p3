"""Check join images in the quadratic transformation and the generic cover budget."""
from itertools import combinations

# The labels of the joins are the tangent line (t) or the proper join (j)
# in the two-root cluster with point 1 above 0, and three distinct joins otherwise.
for images, roots in ((("a","b","c"), (0,1,2)), (("j","j","t"), (0,0,2)),
                      (("t","t","t"), (0,0,0))):
    for i,j in combinations(range(3), 2):
        if images[i] == images[j]:
            assert roots[i] == roots[j]
h = (0,2,2,2,1,1,1,1,1)
p = (0,2,2,1,1,1,1,0,0)
profiles = set()
for chosen in combinations(range(4,9),2):
    if not set(chosen) & {7,8}:
        continue
    for n in range(2,6):
        for indices in combinations(range(1,9),n):
            row = set(indices)
            if 3 not in row or len(row & set(chosen)) != 1:
                continue
            degree = 5-sum(h[i] for i in row)
            kernel = 4-sum(p[i] for i in row)
            if degree < 0 or kernel < 0 or len(row & {1,2}) > 1:
                continue
            if kernel and kernel-1 < 2*(1-len(row & {1,2})):
                continue
            if degree == 1 and kernel > 2:
                continue
            if degree == 2 and row & {7,8}:  # the prescribed reducible ruling fiber
                continue
            if not kernel and degree:  # the residual tangent line has input degree zero
                continue
            profiles.add((degree,kernel))
assert profiles == {(0,0), (0,1)}
print("PASS: inverse cluster coincidences and both contracted double-direction profiles")
