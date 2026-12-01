"""Check the one-axis mark partition and the unique full-pair line bound."""
from itertools import combinations, product

pairs = list(combinations(range(3), 2))
assert all(set(a) & set(b) for a,b in combinations(pairs, 2))
for pure_sites in ((1,1), (2,)):
    sizes = (2,2,2,*pure_sites)
    choices = set()
    for mask in product((0,1), repeat=len(sizes)):
        if sum(x*y for x,y in zip(sizes,mask)) == 4 and sum(x*y for x,y in zip(pure_sites,mask[3:])) <= 1:
            choices.add(tuple(i for i,flag in enumerate(mask) if flag))
    assert choices == set(pairs)
rows = set()
for s,r,o,a in product(range(4), range(4), (0,1), range(4)):
    i = 20-s-r+o-a
    if o <= min(s,r) and 0 <= i <= 12:
        rows.add((s,r,o,a,i))
assert {(a,i) for s,r,j,a,i in rows if a==2} == {(2,12)}
assert {(s,r,j,i) for s,r,j,a,i in rows if a==2} == {(3,3,0,12)}
rows = {row for row in rows if not (row[0]-row[2] == 3 and row[4] == 12)}
assert rows == {(2,3,0,3,12), (3,3,1,3,12), (3,3,0,3,11)}
print('All three exceptional values are distinct exterior marks; three mark partitions remain.')
# With eleven exterior isolated points, at most one of three conductor marks can
# require a new isolated point. At most one is nonfinite and at most one is an
# exceptional polar root. The only way to cover the other two is to use both.
marks = set(range(3))
choices = [set()] + [{d} for d in marks]
possibilities = [(bad, root) for bad, root in product(choices, repeat=2)
                 if len(marks-bad-root) <= 1]
assert len(possibilities) == 6
assert all(len(bad) == len(root) == 1 and bad.isdisjoint(root) for bad,root in possibilities)
print('The eleven-point row also excludes transverse multiplicity two.')
