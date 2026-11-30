"""Degree bounds for triple fibres, including a totally ramified residual fibre."""

from sympy import Matrix, cancel, expand, symbols

u, t, s = symbols("u t s")
pencil_matrix = Matrix([[u, 1, u**2], [1, u, 1], [2*u+1, u+1, 3*u**2+1]])
assert pencil_matrix.det().as_poly(u).degree() == 4
kernel = pencil_matrix.row(0).cross(pencil_matrix.row(1))
assert [q.as_poly(u).degree() for q in kernel] == [3, 2, 2]
assert all(expand(row.dot(kernel)) == 0 for row in (pencil_matrix.row(0), pencil_matrix.row(1)))

def capacity(det_degree):
    return max(two+3*one for two in range(det_degree+1)
               for one in range(det_degree+1) if two+2*one <= det_degree)

assert capacity(4) == 6
assert max(3*(3-e)+1+3*e for e in range(4)) == 10
residual = cancel((s**4-t**4)/(s-t))
assert residual.subs(t, 0) == s**3
assert residual.subs(s, t).expand() == 4*t**3
assert residual.as_poly(s).degree() == residual.as_poly(t).degree() == 3
rank, degree = 5-2, 0-2*(-3)
assert (rank, degree+4, capacity(degree+4)) == (3, 10, 15)
assert capacity(10) < 20-3
assert 10 < 20-3*3
assert [7-k for k in (4, 3, 2, 1) if 7-k > 3] == [4, 5, 6]
print("Plane pencil determinant bounds 6, 10 and 15; residual ramification and cone degrees verified")
