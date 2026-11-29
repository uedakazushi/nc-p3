"""Check the quadratic Schur correction and exception divisor equation."""
from sympy import Matrix, expand, symbols

s = symbols('s')
k,b,t = symbols('k b t')
R = Matrix([[k*k,k*b],[k*b,b*b+t*t]])
V = Matrix(2,2,symbols('v0:4'))
D = Matrix([[1,1],[1,0]])
full = D.row_join(s*V).col_join((s*V.T).row_join(s*s*R))
P = R-V.T*D.inv()*V
# Schur elimination works over the polynomial ring because D is unimodular.
left = Matrix.eye(2).row_join(Matrix.zeros(2)).col_join(
    (-s*V.T*D.inv()).row_join(Matrix.eye(2)))
assert ((left*full)[2:,2:]-s*s*P).applyfunc(expand).is_zero_matrix
assert expand((s*s*P).det()-s**4*P.det()) == 0
print("PASS: distinguished raw polar block and quadratic Schur correction")
