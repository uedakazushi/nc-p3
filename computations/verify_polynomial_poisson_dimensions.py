"""Exact dimensions of the six cones of integrable cubic one-forms on a fixed four-space."""
from itertools import combinations, combinations_with_replacement
from math import prod
from sympy import Matrix, Poly, diff, symbols

X = symbols('x0:4')
T = symbols('t')


def monomials(variables, degree):
    return [prod(word) for word in combinations_with_replacement(variables, degree)]


CUBICS = monomials(X, 3)


def gradient(f):
    return Matrix([diff(f, x) for x in X])


def rank(forms):
    def coefficients(form):
        return [Poly(f, *X).coeff_monomial(m) for f in form for m in CUBICS]
    matrix = Matrix([coefficients(form) for form in forms]).to_DM()
    return matrix.rank()


def log_form(polys, residues):
    return sum((v * prod(polys[:j] + polys[j + 1:]) * gradient(f)
                for j, (v, f) in enumerate(zip(residues, polys, strict=True))), Matrix.zeros(4, 1))


def jacobian(polys, polys_bases, residues, residue_basis):
    columns = [log_form(polys, v) for v in residue_basis]
    for j, basis in enumerate(polys_bases):
        for u in basis:
            changed = list(polys)
            changed[j] = polys[j] + T * u
            columns.append(log_form(changed, residues).diff(T).subs(T, 0))
    return columns


def rational_form(f, g, degree_f, degree_g):
    return degree_g * g * gradient(f) - degree_f * f * gradient(g)


def rational_tangent(f, g, degree_f, degree_g):
    return ([rational_form(m, g, degree_f, degree_g) for m in monomials(X, degree_f)]
            + [rational_form(f, m, degree_f, degree_g) for m in monomials(X, degree_g)])


def linear_change(form, a, b):
    """Derivative of pulling a one-form back by x_a -> x_a + t*x_b."""
    result = X[b] * form.diff(X[a])
    result[b] += form[a]
    return result


def pullback_tangent():
    plane = X[:3]
    basis = [m * (X[a] * gradient(X[b]) - X[b] * gradient(X[a]))
             for a, b in combinations(range(3), 2) for m in monomials(plane, 2)]
    sample = sum((c*f for c, f in enumerate(basis, 1)), Matrix.zeros(4, 1))
    return basis + [linear_change(sample, j, 3) for j in range(3)]


def exceptional_tangent():
    # The foliation is spanned by Euler, the weighted diagonal field, and a Jordan field.
    euler = Matrix(X)
    diagonal = Matrix([(4*j - 5)*x for j, x in enumerate(X)])
    jordan = Matrix([0, *X[:3]])
    vectors = Matrix.hstack(euler, diagonal, jordan)
    form = Matrix([(-1)**j * vectors.extract([i for i in range(4) if i != j], range(3)).det()
                   for j in range(4)])
    return [linear_change(form, a, b) for a in range(4) for b in range(4)]


def ranks():
    x, y, z, w = X
    q = x*x + 2*x*y + 3*y*y + z*w
    f = x*x + y*y + z*z + w*w
    g = x*x + 2*y*y + 3*z*z + 5*w*w
    h = x*y*z + y**3 + z**3 + w**3
    return [
        rank(jacobian(list(X), [X]*4, (1, 2, 4, -7),
                      [(1,0,0,-1), (0,1,0,-1), (0,0,1,-1)])),
        rank(jacobian([x, y, q], [X, X, monomials(X, 2)], (1,3,-2),
                      [(2,0,-1), (0,2,-1)])),
        rank(rational_tangent(f, g, 2, 2)),
        rank(rational_tangent(x, h, 1, 3)),
        rank(pullback_tangent()),
        rank(exceptional_tangent()),
    ]


if __name__ == '__main__':
    value = ranks()
    assert value == [15, 17, 17, 22, 18, 14], value
    print('PASS: fixed-coordinate affine dimensions', value)
