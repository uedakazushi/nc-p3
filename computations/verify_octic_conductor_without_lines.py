"""Exclude geometric lines in the candidate conductor of a rational quartic system.

A finite-field fibre suffices by properness of the Grassmannian of lines.
The equal-rank checks ensure the two pieces of the relation module lift.
"""

from functools import reduce
from itertools import combinations_with_replacement

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_octic_adjoint_centre_test import (
    PRIME, example_quartics, jet_rank, monomials, product, rank,
)


def relations(sections, extra, degree):
    words = [(row, word) for row in range(4)
             for word in combinations_with_replacement(range(4), degree - int(row > 0))]
    terms = monomials(4 * degree)
    columns = []
    for row, word in words:
        form = extra[row]
        for i in word:
            form = product(form, sections[i])
        columns.append([form.get(term, 0) for term in terms])
    matrix = DomainMatrix.from_Matrix(sp.Matrix(columns)).convert_to(sp.GF(PRIME))
    kernel = matrix.transpose().nullspace().to_Matrix()
    return words, [[int(c) % PRIME for c in vector] for vector in kernel.tolist()]


def conductor_matrix(variables):
    basis, sections, _ = example_quartics()
    complete = sections.copy()
    terms = monomials(4)
    for form in basis:
        if rank([[f.get(m, 0) for m in terms] for f in complete + [form]]) > len(complete):
            complete.append(form)
    assert len(complete) == 7
    extra = [{(0, 0): 1}] + complete[4:]
    assert jet_rank(8, 2, False) == 24
    assert jet_rank(12, 3, False) == 48
    words2, kernel2 = relations(sections, extra, 2)
    words3, kernel3 = relations(sections, extra, 3)
    assert len(kernel2) == 1 and len(kernel3) == 7
    span = []
    for i in range(4):
        lifted = {(row, tuple(sorted((*word, i)))): c
                  for (row, word), c in zip(words2, kernel2[0])}
        span.append([lifted.get(term, 0) for term in words3])
    assert rank(span) == 4
    columns = [(words2, kernel2[0])]
    for vector in kernel3:
        if rank(span + [vector]) > len(span):
            span.append(vector)
            columns.append((words3, vector))
    assert len(columns) == 4
    ring = sp.GF(PRIME).poly_ring(*variables)
    coordinates = (*variables, 1)
    def component(words, vector, row):
        expr = sum(c * sp.prod(coordinates[i] for i in word)
                   for (j, word), c in zip(words, vector) if j == row)
        return ring.from_sympy(expr)
    matrix = [[component(w, v, row) for w, v in columns] for row in range(1, 4)]
    return DomainMatrix(matrix, (3, 4), ring)


def main():
    x, y, z = variables = sp.symbols("x y z")
    matrix = conductor_matrix(variables)
    forms = []
    for i in range(4):
        minor = matrix.extract(range(3), [j for j in range(4) if j != i]).det()
        forms.append(sp.Poly(matrix.domain.to_sympy(minor), *variables, modulus=PRIME))

    # On the line at infinity of the test plane, homogeneous leading parts suffice.
    infinity = []
    for form, degree in zip(forms, (6, 5, 5, 5)):
        top = sum(c * x**a * y**b for (a, b, k), c in form.terms()
                  if k == 0 and a + b == degree)
        infinity.append(sp.Poly(top, x, y, modulus=PRIME))
    assert reduce(sp.gcd, infinity).is_one

    def plane(form):
        return form.as_expr().subs(z, 0)
    sliced = [plane(form) for form in forms]
    quotient = sp.groebner(sliced, x, y, modulus=PRIME, order="grevlex")
    assert quotient.is_zero_dimensional
    def remainder(expr):
        return quotient.reduce(sp.Poly(expr, x, y, modulus=PRIME).as_expr())[1]

    a, b = [[remainder(plane(form.diff(v))) for v in variables] for form in forms[1:3]]
    tangent = [remainder(a[(i+1)%3]*b[(i+2)%3] - a[(i+2)%3]*b[(i+1)%3])
               for i in range(3)]
    curvature = sum(remainder(tangent[i]*tangent[j])
                    * remainder(plane(forms[1].diff(u).diff(v)))
                    for i, u in enumerate(variables) for j, v in enumerate(variables))
    unit = sp.groebner(sliced + [remainder(curvature)], x, y, modulus=PRIME, order="grevlex")
    assert len(unit.polys) == 1 and unit.polys[0].is_one
    print("PASS: jets 24,48; relation dimensions 1,7; no point at infinity; "
          "tangent Hessian is a unit on the slice; no geometric conductor line")


if __name__ == "__main__":
    main()
