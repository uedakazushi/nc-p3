"""Verify curve degrees, intersection budgets and chain partitions with a contracted cubic."""
from itertools import combinations_with_replacement

# 0 <= 2+d-2d²/5 has just the positive integers 1,2,3.
assert [d for d in range(1,10) if 10+5*d-2*d*d >= 0] == [1,2,3]
assert all(2*(d+1)**2-5*(d+1) > 2*d*d-5*d for d in range(3,10))
cubic=(1,2)
def meet(a,b):
    return a[0]*b[1]+a[1]*b[0]
assert meet(cubic,(1,1))==3 < 9+6-10
assert max(meet(cubic,t) for t in [cubic,cubic[::-1]])==5 < 9+9-10
assert [meet(cubic,t) for t in [(1,0),(0,1)]] == [2,1]
possible=[]
for count in range(1,11):
    for lengths in combinations_with_replacement(range(1,11),count):
        if sum(lengths)==10 and sum(i>=2 for i in lengths)==4 and 1 in lengths:
            possible.append(lengths)
assert set(possible)=={(1,1,2,2,2,2),(1,2,2,2,3)}
print("Contracted degrees 1, 2, 3; exactly two surviving chain partitions with a cubic.")
