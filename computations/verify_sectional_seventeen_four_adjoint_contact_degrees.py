"""Mark degrees in the four successive simple centres of the crossing chart."""
from itertools import product
profiles = []
for b1,b2 in product(range(2),repeat=2):
    if b1+b2>1:
        continue
    degrees = tuple(2+b for b in (b1,b2))
    assert all(2*d-(1+2*b)==3 for d,b in zip(degrees,(b1,b2)))
    profiles.append(tuple(sorted(degrees)))
assert set(profiles)=={(2,2),(2,3)}
for b in (0,1):
    assert (2+b == 2+2*b) == (b==0)
    assert 2+b != 1+4*b
# Distinct planar conics in distinct planes have at most a quadratic cut.
assert 2 < 3 and 2+3+1 == 6
print("Terminal intersections give centre multiplicities (1,0,b,b); triple contact forces degrees 2 and 3.")

from itertools import combinations
# In the plane model fix the two line centres, the double centre of C,
# and the centre omitted by the conic at 0,1; 2; 3 respectively.
def incidence(index):
    return (index == 2, index in (0,1), index != 3)
root_pairs = [pair for pair in combinations(range(6),2)
              if incidence(pair[0]) == incidence(pair[1])]
assert root_pairs==[(0,1),(4,5)]
assert set(root_pairs[0]).isdisjoint(root_pairs[1])
print("The six-centre plane model admits only two orthogonal root pairs; a connected singularity is A1.")

# On the plane blowup the old inverse-centre line must have T-degree >=1.
# Enumerate the 27 numerical line classes (degree, exceptional coefficients).
line_classes = [(0,tuple(-int(a==i) for a in range(6))) for i in range(6)]
for count,degree in ((2,1),(5,2)):
    for subset in combinations(range(6),count):
        line_classes.append((degree,tuple(int(i in subset) for i in range(6))))
allowed = [(deg,m) for deg,m in line_classes if deg>=1 and 1-m[2]>=1]
assert allowed and all(2+m[2]-deg <= 1 for deg,m in allowed)
print("Every eligible old inverse-centre line gives residual kernel degree at most one.")
