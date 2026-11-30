"""Check the symmetric conic residue, the contracted chain and the projection degree."""
from sympy import Matrix, eye, expand, symbols, trace

B = Matrix([[2, 1, 0], [1, 1, 1], [0, 1, 3]])
assert B.det() != 0
l0,l1,l2,l3,l4,l5 = symbols("l0:6")
L = Matrix([[l0,l1,l2], [l1,l3,l4], [l2,l4,l5]])
H = Matrix([[3,-1,2],[-1,0,3],[2,3,1]])
T = B.inv()*L*B.inv()
assert expand(trace(T*B)-trace(L*B.inv())) == 0
assert expand(trace(T*H)-trace(L*B.inv()*H*B.inv())) == 0
x = Matrix(symbols("x:3"))
assert (x.T*T*x)[0].diff(x[0], x[1]).expand() == (2*T[0,1]).expand()

for length in (2, 4):
    chain = Matrix(length,length, lambda i,j: -2 if i==j else int(abs(i-j)==1))
    ones = Matrix.ones(length,1)
    assert (ones.T*chain*ones)[0] == -2
    assert (chain*ones)[0] == (chain*ones)[-1] == -1
    assert len([v for v in chain*ones if v]) == 2
    for at_d, extra_q in ((1,0),(2,0),(1,1)):
        residual_degree = 8-2-at_d-extra_q
        assert 8-residual_degree in (3,4)
print("PASS: symmetric conic trace identities, both exceptional chains and projection degrees")
