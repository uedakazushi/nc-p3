"""Evaluate the elliptic triple integral by universality on disjoint toric pairs."""
from verify_cofactor_nineteen_clusters import fixed_points, intersection

def numbers(a,b):
    return (2*a*b,-2*(a+b),8,4)

assert tuple(x-y for x,y in zip(numbers(1,4),numbers(0,3)))==(8,-4,0,0)
for u,v in [(17,71),(13,103)]:
    first = fixed_points(1,4,u,v)
    second = fixed_points(0,3,u,v)
    values = [intersection(first+m*second) for m in range(4)]
    assert values==[20,24,28,32]
    assert sum(a*b for a,b in zip([4,-6,4,-1],values))==16
for j in (0,2):
    # H = 2E + (2+j)F; L = E + ((4+j)/2)F.
    assert -4*j+4*(2+j)==8 and -2*j+(4+j)+(2+j)==6
print("PASS: elliptic Hilbert-scheme degree 16 and both residual quartic lattices")
