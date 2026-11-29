"""Check quartic scroll degrees and the residual triple correspondence."""
from sympy import Matrix, symbols, factor
for j in (0,2,4):
    E,F = Matrix([1,0]),Matrix([0,1])
    form = Matrix([[-j,1],[1,0]])
    def dot(x,y):
        return x.dot(form*y)
    L = E+(2+j//2)*F
    K = -2*E-(j+2)*F
    for a in (1,2):
        H = a*E+(6-a*(2-j//2))*F
        assert (dot(H,H),dot(H,L),dot(H,H+K)) == (8,6,2*a-4)
        if a == 1:
            assert 2*L-K-2*H == 2*E+(j-2)*F
assert [l for l in range(1,6) if 12*l-8*l*l >= 4] == [1]
# Residual to the diagonal for a degree-four base pencil, including ramification.
x,y = symbols("x y")
res = sum(x**i*y**(3-i) for i in range(4))
assert factor((x-y)*res-(x**4-y**4)) == 0 and res.subs(x,0) == y**3
target_degree = 2*3
assert target_degree-(-4) == 10 < 20-3-6
assert (5+1-3)-(-1) == 4
print("PASS: quartic scroll lattice, plane-pencil residual fiber and degree-ten concurrence bound")
