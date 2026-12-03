"""Exact tests of the smooth, cone, partner, and self-extension presentations."""

from itertools import combinations, combinations_with_replacement

import sympy as sp


letters = sp.symbols("x y z w")
x, y, z, w = letters


def monomials(degree):
    return [sp.prod(terms) for terms in combinations_with_replacement(letters, degree)]


def coefficients(polynomial, basis):
    poly = sp.Poly(polynomial, *letters)
    return sp.Matrix([poly.coeff_monomial(term) for term in basis])


def quotient_layer(quadrics, degree):
    basis = monomials(degree)
    relations = [coefficients(q*m, basis) for q in quadrics
                 for m in monomials(degree-2)] if degree >= 2 else []
    relation_matrix = sp.Matrix.hstack(*relations) if relations else sp.zeros(len(basis), 0)
    quotient_map = sp.Matrix.vstack(*(v.T for v in relation_matrix.T.nullspace()))
    return basis, quotient_map


def multiplication_ranks(quadrics, matrix):
    ranks = []
    for degree in range(4):
        target, quotient = quotient_layer(quadrics, degree+1)
        columns = [sp.Matrix.vstack(*(quotient*coefficients(m*entry, target) for entry in col))
                   for col in (matrix.col(0), matrix.col(1)) for m in monomials(degree)]
        ranks.append(sp.Matrix.hstack(*columns).rank())
    return ranks


def intersection_dimension(quadrics, forms):
    basis = monomials(2)
    web = sp.Matrix.hstack(*(coefficients(q, basis) for q in quadrics))
    products = sp.Matrix.hstack(*(coefficients(a*b, basis) for a in forms for b in letters))
    return web.rank() + products.rank() - web.row_join(products).rank()


def check(quadrics, matrix, partner):
    # Monomial spans and ranks are computed over Q.
    assert sp.groebner(quadrics, *letters).is_zero_dimensional
    assert multiplication_ranks(quadrics, matrix) == [2, 6, 6, 2]
    assert multiplication_ranks(quadrics, partner) == [2, 6, 6, 2]
    gb = sp.groebner(quadrics, *letters)
    for product in (matrix*partner, partner*matrix):
        assert all(gb.reduce(p.expand())[1] == 0 for p in product)


def check_one_edge():
    # Finite-edge web from the plane-colon example; test the 16 unknown entries
    # of the prolongation on its genuine symmetric CI edge.
    coefficients_m = sp.Matrix([[1, 1, 1, 1], [1, 2, 3, 5],
                                [1, 4, 9, 11], [1, 8, 27, 42]])
    check_transverse_web(coefficients_m)
    linear = sp.Matrix([letters])*coefficients_m
    web = tuple(a*b for a, b in zip(letters, linear))
    basis, quotient = quotient_layer(web, 2)
    product = sp.Matrix.hstack(*(quotient*coefficients(a*b, basis)
                                 for a in letters for b in letters))
    kernel = sp.Matrix.hstack(*product.nullspace())
    equations = []
    for row in range(4):
        for col in range(4):
            elementary = sp.zeros(4)
            elementary[row, col] = 1
            composite = product*sp.kronecker_product(sp.eye(4), elementary)*kernel
            equations.append(composite.reshape(composite.rows*composite.cols, 1))
    prolongations = sp.Matrix.hstack(*equations).nullspace()
    assert len(prolongations) == 1
    witness = prolongations[0].reshape(4, 4)
    assert witness == sp.eye(4)*witness[0, 0] and witness.det() != 0


def check_transverse_web(matrix_m):
    # Fix sum(a_i)=1 and take z=sum((i+1)*a_i) as projection coordinate.
    parameters = (x, y, 4-3*x-2*y-z, z+2*x+y-3)
    unit = sp.eye(4)
    gram = sum((a*(unit[:, i]*matrix_m[:, i].T + matrix_m[:, i]*unit[:, i].T)
                for i, a in enumerate(parameters)), sp.zeros(4))
    triples = list(combinations(range(4), 3))
    cubics = [gram.extract(rows, cols).det()
              for i, rows in enumerate(triples) for cols in triples[i:]]
    basis = sp.groebner(cubics, x, y, z, domain=sp.QQ, order="grevlex").fglm("lex")
    assert [p.LM().exponents for p in basis.polys] == [(1,0,0), (0,1,0), (0,0,10)]
    eliminant = sp.Poly(basis.polys[-1].as_expr(), z)
    assert eliminant.degree() == 10 and eliminant.gcd(eliminant.diff()).degree() == 0
    assert sorted((f.degree(), multiplicity) for f, multiplicity in eliminant.factor_list()[1]) == (
        [(1, 1)]*4+[(6, 1)])
    # The web is projectively finite by verify_dual_plane_colon_certificate;
    # the ten simple points exhaust the degree-ten symmetric rank-two locus.


def main():
    web = (x*y, x*z+y*w, x**2+z**2, y**2+w**2)
    smooth = sp.Matrix([[x, -y], [w, z]])
    check(web, smooth, smooth.adjugate())
    cone = sp.Matrix([[x, z], [z, y]])
    check((cone.det(), x*x, y*y, w*w), cone, cone.adjugate())
    partners = sp.Matrix([[x, z], [0, y]])
    check(web, partners, partners.adjugate())
    self_extension = sp.Matrix([[x, w], [0, x]])
    check(web, self_extension, sp.Matrix([[y, z], [0, y]]))
    assert intersection_dimension(web, (x, y)) == 2
    transversal = (x*y, x*x+z*z, y*y+w*w, z*w+x*x+y*y)
    assert sp.groebner(transversal, *letters).is_zero_dimensional
    assert intersection_dimension(transversal, (x, y)) == 1
    square = sp.Matrix([[x, y+z], [0, x]])
    check(tuple(a*a for a in letters), square, square.adjugate())
    check_one_edge()
    print("PASS: both multiplication rank profiles and zero composites for five types;"
          " self-extensions, ten transverse nodes, and scalar one-edge prolongation.")


if __name__ == "__main__":
    main()
