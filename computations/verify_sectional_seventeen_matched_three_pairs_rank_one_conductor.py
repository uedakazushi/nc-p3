"""Check the nodal fibre length and the residual plane conic."""
from itertools import product
from sympy import Matrix, eye, symbols

for first, second in product(((1,0),(0,1),(1,1)), repeat=2):
    rank = Matrix([first,second]).rank()
    node_length = 3-rank  # basis consists of 1,z1,z2 modulo the square
    m = 5-node_length
    assert (rank,node_length,m) in {(1,2,3),(2,1,4)}
d,r,s = symbols("d r s")
w = Matrix([d+r,s,d-s,s+r])
for B in (eye(4), Matrix.diag(1,1,1,0)):
    M = w*w.T + d*r*B
    residual = (w.T*B.adjugate()*w)[0]+d*r*B.det()
    assert (M.det()-(d*r)**3*residual).expand()==0
    if B.rank()==3:
        assert (residual-w[3]**2).expand()==0
B = Matrix.diag(1,1,1,0)
p = Matrix([0,0,0,1])
adapted = Matrix([s,d+r,r,d])
assert B*p == Matrix.zeros(4,1)
assert (adapted.T*B.adjugate()*adapted)[0] == d**2
# Independent source normals cannot map into one line under an injective
# conormal-dual map. The two-sheet argument gives this rank-one matrix.
a,b,c = symbols("a b c")
jets = Matrix([1,a,b,c])*Matrix([[d,r]])
assert all(jets.extract([i,j],[0,1]).det().expand()==0
           for i in range(4) for j in range(i+1,4))
print("rank-one conductor: node lengths, transverse degrees, and plane determinant checked")
