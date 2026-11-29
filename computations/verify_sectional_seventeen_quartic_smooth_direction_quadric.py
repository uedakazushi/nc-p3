"""Check all bidegrees and base multiplicities on the smooth normalized direction quadric."""
from itertools import combinations_with_replacement


def outside(budget, lower=1):
    if budget == 0:
        yield ()
    for m in range(lower, 4):
        if m*m <= budget:
            for rest in outside(budget-m*m, m):
                yield (m,)+rest


rows = set()
for a in range(4):
    b = 6-a
    for core in combinations_with_replacement(range(6), 4):
        if sum(core) != 5:
            continue
        for extra in outside(2*a*b-8-sum(m*m for m in core)):
            g = (a-1)*(b-1)-sum(m*(m-1)//2 for m in core+extra)
            rows.add(((a,b),core,extra,g))
assert rows == {
    ((2,4),(1,1,1,2),(1,),2),
    ((3,3),(1,1,1,2),(1,1,1),3),
    ((3,3),(0,1,2,2),(1,),2),
}
assert sorted({a*(b-2)+b*(a-2) for (a,b), *_ in rows}) == [4,6]
print("PASS: three smooth-quadric base profiles and residual degrees four and six")
for (a,b), core, extra, genus in rows:
    if (a,b) == (3,3):
        assert len(extra) == core.count(1) == sum(2*m-m*m for m in core)
