"""Check the circuit combinatorics and the exact interpolation ranks in the proof."""
from itertools import combinations
from sympy import Matrix, symbols

labels = set(range(5))
triples = list(map(set, combinations(labels,3)))
for length in range(1,4):
    for family in combinations(triples,length):
        if all(len(a & b)<=1 for a,b in combinations(family,2)):
            assert length <= 2 and set.intersection(*family)
nodes = [-4,-1,0,2,5]
V = Matrix([[t**k for t in nodes] for k in range(3)])
kernel = Matrix.hstack(*V.nullspace())
assert all(kernel.extract(pair,[0,1]).det()!=0 for pair in combinations(range(5),2))

# Every four lines in general position can be put in this projective frame.
lines = [Matrix(v) for v in [(1,0,0),(0,1,0),(0,0,1),(1,1,1)]]
vertices = [a.cross(b) for a,b in combinations(lines,2)]
assert all(Matrix.hstack(*subset).rank()==3 for subset in combinations(vertices,4))
assert Matrix([[x*x,x*y,x*z,y*y,y*z,z*z] for x,y,z in vertices]).rank()==6
# A pencil supported on seven locations, with minimum weight six,
# must admit one combination omitting each prescribed location.
pencil = Matrix([[1,t] for t in range(7)])
assert all(pencil.extract(pair,[0,1]).det()!=0 for pair in combinations(range(7),2))
print("PASS: all five-label triple patterns, separator relation projections and quadrilateral ranks")
