"""Check the direction cycle classes and fixed jet spans in both conductor types."""
from sympy import Matrix, eye, symbols, zeros

basis = [eye(9).col(i) for i in range(9)]
m, e1, e2, e3, e4, e5, e6, e7, e8 = basis
a = m-e1-e2
v = m-e1-e3
net = 2*m-e1-e7-e8
assert (a-e7)+(v-e8)+(e1-e3)+e2+2*e3 == net
assert 2*(a-e7)+(e7-e8)+2*(e2-e3)+(e1-e3)+3*e3 == net
intersection = eye(9)*-1
intersection[0,0]=1
h = 5*m-2*e1-2*e2-2*e3-e4-e5-e6-e7-e8
assert [(h.T*intersection*i)[0] for i in (e2,e3,e1-e3,e2-e3)] == [2,2,0,0]
# Coordinates for the secant from a to the other direction and the independent tangent.
assert Matrix([[1,0,0],[1,1,0],[0,0,1]]).rank() == 3
n = Matrix([[0,0,0],[1,0,0],[0,1,0]])
k = symbols('k', nonzero=True)
unit = Matrix([1,0,0])
assert n**3 == zeros(3)
assert Matrix.hstack(unit, n*unit, k*n*n*unit).det() == k
print("PASS: both residual cycles, exceptional degrees, mixed double and curvilinear triple fibers")
for length in (2, 3):
    shift = Matrix(length, length, lambda i, j: int(i+1 == j))
    socle = shift**(length-1)
    assert socle.rank() == 1 and socle**2 == zeros(length)
print("PASS: evaluation line is the square-zero socle image in each generic fiber")
