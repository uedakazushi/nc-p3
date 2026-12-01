"""Intersection and centre budgets for the lower bound on adjoint singularities."""
from itertools import product, combinations
def intersection(a,b):
    # Coordinates are P0, D'_0 and the four total exceptional coefficients.
    return 3*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))
H = (2,0,-1,-1,-1,-1)
for distinguished in range(4):
    P = (1,1,*[-int(j==distinguished) for j in range(4)])
    assert intersection(P,H)==7 and intersection(P,P)==3
assert 3+3+2 > 7
profiles = []
for a,b,c,d in product(range(2),repeat=4):
    n = 2*(a+b)+c+d
    if 2*n-(a+b+c+d)==3:
        profiles.append((a,b,c,d,n))
assert set(profiles)=={(1,0,0,0,2),(0,1,0,0,2)}
vertices = set(range(4))
for pair in combinations(vertices,2):
    matching = [set(pair),vertices-set(pair)]
    assert all(any(vertex not in edge for edge in matching) for vertex in vertices)
print("PH=7 for every distinguished centre; the one-singularity budget needs eight. Two-root conic and matching budgets checked.")
