"""E6 reduced cubic: verify the genus-two branch and genus-four satellite data."""


def pair(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))


exc = [(0,*[-int(i==j) for j in range(6)]) for i in range(6)]
roots = [tuple(x-y for x,y in zip(a,b)) for a,b in zip(exc,exc[1:])]
roots += [(1,1,1,1,0,0,0)]
J = (4,2,1,1,1,0,0)
assert tuple(pair(J,r) for r in roots) == (1,0,0,1,0,0)
fundamental = (1,2,3,2,1,2)
assert [fundamental[i] for i,r in enumerate(roots) if pair(J,r)] == [1,2]
assert tuple(a+b for a,b in zip(exc[-1],map(sum,zip(*roots[:5])))) == exc[0]
assert {2*i+3*j for i in range(13) for j in range(13) if 2*i+3*j<13} == {0,*range(2,13)}
# For truncations of the smooth/cusp fibre product count free jet coefficients
# in the normalization, the local ring, and the conductor independently.
for order in range(4,15):
    dimensions = [2*order,1+(order-1)+(order-2),(order-1)+(order-2)]
    normal, ring, conductor = dimensions
    assert (normal-ring,normal-conductor)==(2,3)
    assert normal-conductor != 2*(normal-ring)
# Total transforms at d,a,b: the fibre would need multiplicities (1,1,1)
# although its strict transform cannot meet the first strict exceptional negatively.
strict_d = (0,-1,1,1)
smooth_fibre = (1,1,1,1)
assert pair(strict_d,smooth_fibre) == -1
print("E6 genus-two branch orders, conductor defect and satellite exclusion verified.")
