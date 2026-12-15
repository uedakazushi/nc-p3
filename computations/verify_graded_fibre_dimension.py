"""Rational checks for the unipotent exceptions and all mixed spectra.

Use the action on horizontal cubic one-forms times inverse determinant.
Differentiate the whole block group, without assuming triangularity.
"""
from itertools import product, combinations
from sympy import Matrix, Poly, eye, zeros, symbols
from verify_graded_orbit_samples import monomials

v = Matrix(symbols("x y z t"))
x, y, z, t = v


def action(A, form):
    return (form.jacobian(v)*A.T*v + A*form - A.trace()*form).applyfunc(
        lambda u: u.expand())


def matrix_unit(i, j):
    return eye(4)[:, i]*eye(4)[j, :]


def exceptions():
    cubic = monomials(3)
    data = [(eye(4)[:, i]*x**a*y**b*z**c*t**d)
            for i in range(4) for a, b, c, d in cubic]
    # Assemble coefficient vectors for the Euler and infinitesimal equations.
    rows = {}
    for col, form in enumerate(data):
        for key, form_coeffs in [('radial', [v.dot(form)])] + [
                ((i, j), action(matrix_unit(i, j), form))
                for i, j in combinations(range(4), 2)]:
            for idx, expr in enumerate(form_coeffs):
                for power, coeff in Poly(expr, *v).terms():
                    if coeff:
                        rows.setdefault((key, idx, power), [0]*len(data))[col] = coeff
    for excluded, expected in [({(0, 1), (2, 3)}, 3), ({(1, 2)}, 2), (set(), 1)]:
        system = Matrix([r for (key, _, _), r in rows.items() if key not in excluded])
        assert len(data)-system.rank() == expected
        print("excluded directions", sorted(excluded), "invariant dimension", expected)


def mixed(blocks, form, weights, translations):
    assert v.dot(form).expand() == 0
    jac = form.jacobian(v)
    skew = jac - jac.T
    assert skew.det().expand() == 0
    assert action(Matrix.diag(*weights), form) == form
    # Verify the entire block stabilizer Lie algebra, including scalars.
    basis = [matrix_unit(i, j) for block in blocks for i, j in product(block, repeat=2)]
    eqs = Matrix.hstack(*(action(A, form) for A in basis))
    coeff = Matrix([list(row.applyfunc(lambda u: Poly(u, *v).coeff_monomial(m)))
                    for row in (eqs[i, :] for i in range(4)) for m in monomials(3)])
    generators = [sum((matrix_unit(i, i) for i in block), zeros(4)) for block in blocks]
    generators += [matrix_unit(i, j) for i, j in translations]
    assert len(basis)-coeff.rank() == len(generators) == 4
    assert all(action(A, form) == zeros(4, 1) for A in generators)
    assert all(A*B == B*A for A, B in combinations(generators, 2))
    sizes = Matrix([len(b) for b in blocks])
    # Logarithmic derivative of the ordered block eigenvalue map.
    spectral = 4*eye(len(blocks)) - Matrix.ones(len(blocks), 1)*sizes.T
    assert spectral.rank() == len(blocks)-1
    print(tuple(sizes), 'spectrum dimension', spectral.rank(),
          'fixed spectrum translations', len(translations))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("assertions must be enabled")
    exceptions()
    mixed([(0, 1, 2), (3,)], Matrix([3*x**2*t, 3*y**2*t, 0, -3*(x**3+y**3)]),
          (0, 0, -1, 0), [(0, 2), (1, 2)])
    alpha = x**2*Matrix([0, 0, -t, z])
    beta = z**2*Matrix([-y, x, 0, 0])
    mixed([(0, 1), (2, 3)], alpha+beta, (1, 0, 1, 0), [(0, 1), (2, 3)])
    mixed([(0, 1), (2,), (3,)], alpha, (1, 0, 1, 0), [(0, 1)])
