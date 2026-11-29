"""Check all three circuit normal forms, their interpolation kernels and fibers."""
from math import comb
from sympy import Matrix, Rational

assert comb(4,2) == 6
nodes = [-4, -1, 0, 2, 5]
def rows(d, t):
    conditions = []
    for k in range(d):
        row = [0]*4
        row[k], row[k+1] = t, -1
        conditions.append(row)
    for i, j in enumerate(range(d+2,5)):
        row = [0]*4
        row[d+1+i] = t-nodes[j]
        conditions.append(row)
    return Matrix(conditions)

for d in range(1,4):
    points = []
    for i, t in enumerate(nodes):
        if i < d+2:
            point = [t**k for k in range(d+1)]+[0]*(3-d)
        else:
            point = [int(k == i-1) for k in range(4)]
        points.append(point)
        assert (rows(d,t)*Matrix(point)).is_zero_matrix
        assert rows(d,t).rank() == (3 if i < d+2 else 2)
    assert Matrix(points).rank() == 4
    for bidegree in (1,2):
        evaluation = Matrix([[t**k * z for k in range(bidegree+1) for z in point]
                             for t,point in zip(nodes,points)])
        assert evaluation.rank() == 5
    assert rows(d,Rational(1,3)).rank() == 3
print("PASS: plane intersection degree and the three five-point circuit normal forms")

from sympy import eye, symbols
a, b, c, e = symbols("a b c e")
G = Matrix([[a,b],[c,e]])
assert G.adjugate()*G == eye(2)*G.det()
assert G.adjugate()[0,1]-G.adjugate()[1,0] == c-b
print("PASS: adjugate and linear symmetry condition on the middle center line")
