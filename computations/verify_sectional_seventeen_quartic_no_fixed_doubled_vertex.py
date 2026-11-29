"""Enumerate the base budgets on the elliptic ruling over a quadruple branch point."""
from itertools import combinations_with_replacement
from verify_sectional_seventeen_quartic_smooth_direction_quadric import outside

solutions = set()
for t, weights in ((0,(1,1,1,1)), (0,(2,)), (1,(1,1))):
    for a in range(4):
        for core in combinations_with_replacement(range(6),len(weights)):
            if sum(m*n for m,n in zip(core,weights)) != 5-t*(6-2*a):
                continue
            for extra in outside(2*a*(6-a)-8-sum(m*m for m in core)):
                genus = -a*a+7*a-5-sum(m*(m-1)//2 for m in core+extra)
                solutions.add((t,a,genus))
                if t:
                    assert 4-genus < 6-2*a
                else:
                    assert genus>4 or sum(core)>2*a
assert solutions == {(0,2,4),(0,3,5),(0,3,6),(1,1,1),(1,2,4)}
print("PASS: all five elliptic ruling profiles violate the genus, fiber or doubled defect bound")
