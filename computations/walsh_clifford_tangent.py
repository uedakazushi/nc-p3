"""Recover a quadric from the tangent space to cuts of a fixed symmetroid."""

from itertools import combinations_with_replacement, permutations

from flint import nmod_mat, nmod_mpoly_ctx

# The entries M_ij, i <= j, in lexicographic order, as linear forms.
LINEAR = (
    (1, 0, 2, 3), (3, 1, 0, 2), (0, 1, 5, 0), (2, 0, 2, 1),
    (1, 1, 1, 0), (1, 3, 0, 1), (1, 1, 0, 3),
    (2, 4, 3, 0), (3, 1, 1, 0), (0, 0, 1, 4),
)


def monomials(degree):
    return [tuple(m.count(i) for i in range(4))
            for m in combinations_with_replacement(range(4), degree)]


def determinant(matrix):
    det = 0
    for perm in permutations(range(4)):
        term = 1
        for i, j in enumerate(perm):
            term *= matrix[i][j]
            if sum(v > j for v in perm[:i]) % 2:
                term *= -1
        det += term
    return det


def example(prime):
    ring = nmod_mpoly_ctx.get(("x", "y", "z", "w"), prime)
    x = ring.gens()
    matrix = [[None] * 4 for _ in range(4)]
    for (i, j), row in zip(combinations_with_replacement(range(4), 2), LINEAR):
        matrix[i][j] = matrix[j][i] = sum(r*t for r, t in zip(row, x))
    quadric = sum(t*t for t in x)
    return x, determinant(matrix) - quadric**2, quadric


def recovery(prime=101):
    x, quartic, quadric = example(prime)
    two = [x[i]*x[j] for i, j in combinations_with_replacement(range(4), 2)]
    basis = monomials(4)

    def row(poly):
        coeffs = poly.to_dict()
        return [int(coeffs.get(m, 0)) for m in basis]

    jac = [row(t*quartic.derivative(i)) for t in x for i in range(4)]
    tangent = nmod_mat(jac + [row(q*quadric) for q in two], prime)
    annihilator, nullity = tangent.nullspace()
    # First nullity columns of the flint matrix form the kernel basis.
    products = nmod_mat([row(r*q) for r in two for q in two], prime)
    projected = products * annihilator
    constraint = nmod_mat([
        [projected[10*i+j, k] for i in range(10)]
        for j in range(10) for k in range(nullity)
    ], prime)
    coeffs = nmod_mat([[int(m.count(2) == 1)] for m in monomials(2)], prime)
    assert (constraint * coeffs).rank() == 0
    return nmod_mat(jac, prime).rank(), tangent.rank(), constraint.rank()


if __name__ == "__main__":
    result = recovery()
    print("Jacobian, tangent with coordinates, recovery ranks", result)
    assert result == (16, 26, 9)
