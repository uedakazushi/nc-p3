"""Check the new eight-center case when the second kernel line passes through the node."""
from itertools import combinations_with_replacement, product
profiles=[ms for ms in combinations_with_replacement(range(8),8)
          if sum(ms)==20 and sum(m*m for m in ms)==52]
assert profiles==[(2,2,2,2,3,3,3,3)]
# Original degrees and maximal number of triple-center passages for each smooth fixed-part candidate.
for a,b in [(1,0),(0,1),(1,1),(2,1)]:
    for k in range(5):
        assert a+2*b-k>=0 or 5*a+6*b-3*k<0
assert 6*5*2-52==8 and 6*2+5*3-20==7
assert 2*4-2==8-2 and all((14*m-4*m*m)%2==0 for m in (0,1))
print("PASS: four triple and four double centers; nef fixed-part bounds and scroll parity")
