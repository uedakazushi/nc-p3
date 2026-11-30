"""Check the uniform jet bounds and degree-four del Pezzo basepoint profiles."""
from itertools import product

# For k<=2, i >= 4+n(2-k) is weakest at n=4.
# For k>=3 the minimum occurs at i=1,k=3.
for slope, wanted in ((1,4),(2,7),(3,10)):
    lows = [4+4*(2-k)+slope*k for k in (0,1,2)] + [1+3*slope]
    assert min(lows) == wanted
    if slope < 3:
        assert lows.count(wanted) == 1
removed = 0
multiplicities = []
for weighted in (4,7,10):
    m = weighted-removed
    multiplicities.append(m)
    removed += 2*(m//2)
assert multiplicities == [4,3,4]
assert sum(1-m//2 for m in multiplicities) == -2
assert sum((m//2)*(m//2-1)//2 for m in multiplicities) == 2
profiles = {(g,s,d) for g,s,d in product(range(2,5),range(5),range(2))
            if s+2*d == 2*g-3 and s+4*d <= 4}
assert profiles == {(2,1,0),(3,3,0)}
print("PASS: all jet orders above four, blowup residues and genus costs, and the two basepoint profiles")
