"""Exact checks for the Schur determinant and original pencil intersection ledger."""
from sympy import Matrix, symbols, expand

h = symbols('h')
x, y, z = symbols('x y z')
u = Matrix([x, y, z, x+y])
a = Matrix([[x, y, 0, 1], [y, z, 2, x], [0, 2, x+z, 1], [1, x, 1, y]])
b = a.row_join(u).col_join(u.T.row_join(Matrix([[-h]])))
assert expand((u*u.T+h*a).det(method='domain-ge') + h**3*b.det(method='domain-ge')) == 0
pairs = []
for k in range(1, 8):
    used = 1 + 3*k - 5
    if not 0 <= used <= 7:
        continue
    old_degree = k+1
    pairs.append((k, used, 2*k-1-used, old_degree+1-5))
assert pairs == [(2, 2, 1, -1), (3, 5, 0, 0)]
print('Bordered determinant and cubic pencil check passed: k=3, five centres, no further pencil base point.')
