"""Verify the direction budgets and adjunction restriction in both residual quintic rows."""
from itertools import product

for n in (2,3):
    assert all(r*(n-r)>=r for r in range(1,n))
# Split uses at least m conormal length, unsplit requires n|m and consumes at
# least (m/n)*binom(n,2) geometric genus defects away from the fixed point.
def choices(centers, genus):
    result = []
    for splits in product((False,True), repeat=len(centers)):
        if any(not split and m%n for (n,m),split in zip(centers,splits)):
            continue
        cost = sum(m for (n,m),split in zip(centers,splits) if split)
        defect = sum((m//n)*n*(n-1)//2 for (n,m),split in zip(centers,splits) if not split)
        if cost<=2 and defect<=3-genus:
            result.append(splits)
    return result
assert not choices([(3,4)],0) and not choices([(3,3)],1)
assert not choices([(2,1),(2,3)],2)
assert choices([(2,2)],3)==[(True,)]
assert choices([(2,2),(2,2)],2)==[(False,True),(True,False)]
# Coefficient of total exceptional in K_S+2H-P-L, adding E_e in row two.
for nodal,other in [(False,[]),(True,[(2,2)])]:
    centers = [(1,2),(1,2),(2,2)] + other + [(1,0),(1,1)]
    values = [1-2*m+n+int(nodal and i==3) for i,(n,m) in enumerate(centers)]
    assert values[:3] == [-2,-2,-1]
    assert values[-2:] == [2,0]
    if nodal:
        assert values[3]==0
assert -3+2*5-4-1==2
assert (2-1)*(3-1)<3
print("PASS: all quintic transverse budgets and both adjunction and pencil identities")
