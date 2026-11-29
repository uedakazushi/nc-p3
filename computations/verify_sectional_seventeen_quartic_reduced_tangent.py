"""Check the chord identities, multiplicity partitions and cluster mark counts."""
from sympy import Matrix, expand, symbols

s,t,u,v = symbols("s t u v")
# Points [s^2:s*t:t^2] and [u^2:u*v:v^2] determine the unordered-pair chord.
first = Matrix([s*s,s*t,t*t])
second = Matrix([u*u,u*v,v*v])
chord = Matrix([t*v,-(s*v+t*u),s*u])
assert (first.cross(second)-(s*v-t*u)*chord).applyfunc(expand) == Matrix.zeros(3,1)
assert [a for a in range(3) for b in range(4) if a+b>=5] == [2]
assert 4-3-1 == 0 and 4-2-1 == 1
# Total-transform surplus at the two double centers and four simple kernel centers.
input_multiplicities = (1,2,1,1,1,0)
plane_section_orders = (3,3,1,1,1,1)
surplus = tuple(v-m for v,m in zip(plane_section_orders,input_multiplicities))
assert surplus == (2,1,0,0,0,1)
assert sum(e*m for e,m in zip(surplus,input_multiplicities)) == 4
# Check all choices of centers traversed by a direction line; passing c1 conflicts with nefness.
from itertools import product
kernel_multiplicities = (2,2,1,1,1,1)
for hits in product((0,1),repeat=6):
    input_sum = sum(hit*m for hit,m in zip(hits,input_multiplicities))
    kernel_sum = sum(hit*n for hit,n in zip(hits,kernel_multiplicities))
    if input_sum == 4 and kernel_sum <= 4:
        assert hits[0] == hits[-1] == 0
assert 2*input_multiplicities[0]+input_multiplicities[1] > input_multiplicities[1]
print("PASS: binary chord pencil, effective-mark counts and simple centers on three rays")
