"""Symbolic identities for the vertex polar and the multiplicity on a plane."""

from sympy import Matrix, Poly, prod, symbols


def symmetric_matrix(dim, prefix):
    entries = iter(symbols(f"{prefix}:{dim * (dim + 1) // 2}"))
    matrix = Matrix.zeros(dim)
    for i in range(dim):
        for j in range(i, dim):
            matrix[i, j] = matrix[j, i] = next(entries)
    return matrix


u, k = symbols("u k")
v = Matrix([1, 0, 0, 0])
w = Matrix(symbols("w:4"))
constant = Matrix.diag(0, symmetric_matrix(3, "a"))
linear = symmetric_matrix(4, "b")
quadratic = symmetric_matrix(4, "c")
along_line = constant + u * linear + u**2 * quadratic
first_order = (v.T * along_line * (v + u*w))[0].expand().coeff(u, 1)
assert first_order == (v.T * linear * v)[0]
column = Matrix(symbols("d:3"))
plane = Matrix([[0]]).row_join(k*column.T).col_join((k*column).row_join(constant[1:, 1:]))
expected = -(column.T * constant[1:, 1:].adjugate() * column)[0]
assert Poly(plane.det(method="berkowitz"), k).as_dict() == {(2,): expected.expand()}
print("PASS: polarized kernel identity and double conic factor on the vertex plane")

# Any fourth root among three choices lies in a two-dimensional pencil.
z = symbols("z")
roots = symbols("t:6")

fixed = prod(z - a for a in roots[:3])
pencil = [fixed * (z - a) for a in roots[3:]]
weights = [roots[4] - roots[5], roots[5] - roots[3], roots[3] - roots[4]]
assert sum(weight * poly for weight, poly in zip(weights, pencil)).expand() == 0
m = Matrix([[1, a, a**2] for a in roots[:3]])
assert (m.det() - prod(roots[j] - roots[i] for j in range(3) for i in range(j))).expand() == 0
print("PASS: binary quartic pencil relation and independence of three conic directions")

# Restrict a general quadratic and its first normal derivatives to a fixed line.
x = symbols("x:4")
quadrics = [x[i] * x[j] for j in range(4) for i in range(j + 1)]
restrict = {x[2]: 0, x[3]: 0}
monomials = [x[0]**2, x[0]*x[1], x[1]**2, x[0], x[1], x[0], x[1]]
columns = []
for quadratic_form in quadrics:
    value = quadratic_form.subs(restrict)
    normal_a = quadratic_form.diff(x[2]).subs(restrict)
    normal_b = quadratic_form.diff(x[3]).subs(restrict)
    polynomials = [value]*3 + [normal_a]*2 + [normal_b]*2
    columns.append(Matrix([poly.coeff(term) for poly, term in zip(polynomials, monomials)]))
jets = Matrix.hstack(*columns)
assert len(jets.nullspace()) == 3
print("PASS: quadrics vanishing through first order on the full directrix have dimension three")
