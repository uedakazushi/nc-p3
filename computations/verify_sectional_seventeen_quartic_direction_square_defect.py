"""Check defect and input budgets after resolving the singular quadratic direction cover."""
from itertools import combinations_with_replacement
from verify_sectional_seventeen_quartic_smooth_direction_quadric import outside, rows

assert all(g >= 2 for _, _, _, g in rows)
solutions = set()
for a in range(4):
    for core in combinations_with_replacement(range(6), 2):
        if sum(core) != 2*a-1:
            continue
        for extra in outside(2*a*(6-a)-8-sum(m*m for m in core)):
            g = (a-1)*(5-a)-sum(m*(m-1)//2 for m in core+extra)
            solutions.add((a, core, extra, g))
assert solutions == {(1,(0,1),(1,),0), (2,(1,2),(1,1,1),2)}
assert 4 - (7-1)//2 == 1
print("PASS: the double-plane square cut excludes every smooth conic and all but one quadric-cone profile")
