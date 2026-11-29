"""Enumerate the multiplicity profiles of the quintic projection from a triple kernel center."""
from itertools import combinations_with_replacement, product

profiles = set()
for triples in range(2):
    for doubles in range(4):
        singles = 12 - 4*doubles - 9*triples
        if singles < 0:
            continue
        choices = []
        for weight,count in enumerate((singles,doubles,triples),1):
            choices.append([row for row in combinations_with_replacement(range(5),count)
                            if sum(x*x for x in row)<=17 and weight*sum(row)<=13])
        for rows in product(*choices):
            if sum((i+1)*sum(row) for i,row in enumerate(rows)) != 13:
                continue
            if sum(x*x for row in rows for x in row) != 17:
                continue
            twice_genus = sum(map(sum,rows))-5
            if twice_genus in (0,2,4,6):
                profiles.add((*rows,twice_genus//2))
assert profiles == {
    ((0,1,1,1,1,1,2,2),(2,),(),3),
    ((0,1,2,2),(2,2),(),2),
    ((1,1,1,2),(1,3),(),2),
    ((0,0,1),(),(4,),0),
    ((0,2,2),(),(3,),1),
}
print("PASS: five plane-quintic profiles over all partitions of kernel square weight twelve")
