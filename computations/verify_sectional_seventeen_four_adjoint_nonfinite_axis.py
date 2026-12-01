"""Check finite-axis masks and the common-root certificate in each blowdown."""
from itertools import product
partitions=[(2,1,1),(2,2),(3,1),(4,)]
possible=set()
for lengths in partitions:
    for u in product((0,1),repeat=len(lengths)):
        if sum(a*b for a,b in zip(lengths,u))==3:
            possible.add(lengths)
            assert [a for a,b in zip(lengths,u) if b==0]==[1]
assert possible=={(3,1),(2,1,1)}
for chosen in range(3):
    line=[2*int(i==chosen) for i in range(3)]
    d=[(2-l)//2 for l in line]
    assert sum(d)==2 and all(2*a+b==2 for a,b in zip(d,line))
    root_coeff=[2*a+int(b>0)-1 for a,b in zip(d,line)]
    assert root_coeff==[int(i!=chosen) for i in range(3)]
print("Finite-axis centre masks, the three length-two clusters and the unique coefficient-zero root verified.")
