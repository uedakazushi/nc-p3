"""Check the contracted line profiles against the low double cubic base point."""
from itertools import combinations
weights=(3,2,2,2,2,1,1,1)
cubic=(1,1,1,1,1,2,0,0)
admissible=[]
for size in range(1,9):
    for group in combinations(range(8),size):
        if (sum(weights[i] for i in group)==6 and sum(weights[i]>=2 for i in group)<=2
                and sum(cubic[i] for i in group)==3):
            admissible.append(group)
assert admissible==[(0,5,6,7)]
assert sum(weights[i]-cubic[i] for i in admissible[0]) == 3
assert weights[5]-cubic[5] == -1
print("PASS: the low double profile forces the triple and three low centers onto the contracted line")
