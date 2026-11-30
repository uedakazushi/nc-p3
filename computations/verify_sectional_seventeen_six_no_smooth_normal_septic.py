"""Check the finite lower faces in the three normal double-plane blowups and genus costs."""
from itertools import product

for n in (2,3):
    allowed=[j for j in range(4) if 1+n*j>=2*n+4]
    assert allowed==([] if n==2 else [3])
    assert all(i+j>=3 for i,j in product(range(10),repeat=2) if i+n*j>=2*n+2)
# g has a factor r; terms above these bounds cannot enter any initial face below.
exponents=[(a,b) for a,b in product(range(1,12),range(12)) if a+3*b>=10]
face1={v for v in exponents if sum(v)==4}
assert face1=={(1,3)}
after1=[(a+b-4,b) for a,b in exponents]
assert min(a+2*b for a,b in after1)==6
assert {v for v in after1 if sum(v)==3}=={(0,3)}
after2=[(a+b-2,b) for a,b in after1]
assert min(a for a,b in after2)==1
assert {v for v in after2 if sum(v)==4}=={(4,0),(3,1),(2,2),(1,3)}
assert sum((m//2)*(m//2-1)//2 for m in (4,3,4))==2
print("PASS: cubic jet alternatives, normalized 4-3-4 blowups, final cubic and genus cost two")
