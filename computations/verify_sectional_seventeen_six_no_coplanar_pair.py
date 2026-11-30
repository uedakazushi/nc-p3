"""Check the varying inverse form and the two single-parameter mark budgets."""
from sympy import Matrix, diag, symbols, simplify
t = symbols("t")
# Use a dual-number component and a reduced point. The two forms multiply
# to zero and both multiplication pairings vary in the input tangent pencil.
pair0 = Matrix([[0,1,0],[1,0,0],[0,0,1]])
pair1 = Matrix([[3,2,0],[2,0,0],[0,0,5]])
basis = Matrix([[1,2,1],[0,1,1],[2,0,1]])
B = basis * pair0 * basis.T
J = basis * pair1 * basis.T
lam = basis * Matrix([1,0,0])
mu = basis * Matrix([1,0,1])
assert simplify((lam.T*(B+t*J).inv()*mu)[0]) == 0
q, v = B.inv()*lam, B.inv()*mu
assert (q.T*B*v)[0] == (q.T*J*v)[0] == 0
K = diag(1,2,3)
value = (lam.T*(B+t*K).inv()*mu)[0]
assert simplify(value.diff(t).subs(t,0) + (q.T*K*v)[0]) == 0
assert 20 - 13 - 1 - 1 > 3 + 1
assert 20 - 13 - 1 - 2 == 3 + 1
print("PASS: inverse-pencil mixed polar, its first derivative, and mark budgets")
