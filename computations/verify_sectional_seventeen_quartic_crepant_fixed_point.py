"""Verify the intersection and Hodge bounds in the crepant direction-cover case."""
from itertools import combinations_with_replacement, product

possible = set()
for g in (2,3):
    total = 2*g-4
    for length in range(total+1):
        for ms in combinations_with_replacement((1,2), length):
            if sum(ms) != total:
                continue
            for flags in product((0,1), repeat=length):
                if sum(flags)>2:
                    continue
                h_f = 5-sum(m*n for m,n in zip(ms,flags))
                h_square = 8+sum(m*m for m in ms)
                if h_f*h_f <= 2*(18-h_square):
                    possible.add((g,ms,h_f))
                    assert h_f-sum(ms) >= 1 and h_f>2
assert possible == {(3,(2,),3),(3,(1,1),3),(3,(1,1),4)}
print("PASS: Hodge excludes genus two and leaves three input budgets, all positive on a single reduced fixed root")
