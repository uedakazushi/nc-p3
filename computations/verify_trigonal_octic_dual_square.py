"""Exact controls for Koszul lifts and constant-pivot cancellation in the octic dual.

These matrices test the construction and its determinant identity. They do not
claim the existence of a regular window with any of the remaining profiles.
"""
from itertools import combinations
from random import Random
from sympy import Matrix, eye, zeros

rng = Random(14641)


def constant(rows, cols):
    return Matrix(rows, cols, lambda i, j: rng.randrange(-4, 5))


def differential(mats, degree):
    e = mats[0].rows
    source = list(combinations(range(3), degree))
    target = list(combinations(range(3), degree - 1))
    result = zeros(len(target) * e, len(source) * e)
    for j, subset in enumerate(source):
        for index, variable in enumerate(subset):
            i = target.index(subset[:index] + subset[index + 1:])
            result[i*e:(i+1)*e, j*e:(j+1)*e] = (-1)**index * mats[variable]
    return result


def verify(e, r):
    B = e + 8
    n = B - 2*e
    c = 3*e - r
    # Both a single length-e jet and e distinct points are used.
    parameter = zeros(e)
    if r == 0:
        for i in range(e - 1):
            parameter[i, i + 1] = 1
    else:
        parameter = Matrix.diag(*range(e))
    matrices = [parameter, parameter**2 + eye(e), 2*parameter + eye(e)]
    C = eye(3*e)[:, :c].row_join(zeros(3*e, B - c))
    # Mix the rows so that projecting K3 to the last r rows is not a fixed component.
    change = eye(3*e)
    for i in range(3*e):
        for j in range(i):
            change[i,j] = rng.randrange(-2, 3)
    H_coeffs = [constant(n, B) for _ in range(4)]
    ratios = []
    for x in [(1,3,5,7), (2,7,11,-4), (1,-3,2,4)]:
        operators = [x[i+1]*eye(e) - x[0]*a for i,a in enumerate(matrices)]
        k1,k2,k3 = [differential(operators,i) for i in range(1,4)]
        assert k1*k2 == zeros(e,3*e) and k2*k3 == zeros(3*e,e)
        k3 = change*k3
        k2 = k2*change.inv()
        h = sum((scalar*coeff for scalar,coeff in zip(x,H_coeffs)), zeros(n,B))
        large = k3.row_join(C).col_join(zeros(n,e).row_join(h))
        compact = k3[c:,:].row_join(zeros(r,B-c)).col_join(
            (-h[:,:c]*k3[:c,:]).row_join(h[:,c:]))
        large_det = large.det(method='domain-ge')
        small_det = compact.det(method='domain-ge')
        assert large_det == (-1)**(c*e)*small_det
        # Complement of the columns of K1 corresponding to its first block.
        original = (k2*C).col_join(h)
        minor = original[e:,:].det(method='domain-ge')
        denominator = k1[:,:e].det()*small_det
        if denominator:
            ratios.append(minor/denominator)
        else:
            assert minor == 0
    assert ratios and len(set(ratios)) == 1 and abs(ratios[0]) == 1


for e in (2,3):
    for r in range(e):
        verify(e,r)
print('PASS: five admissible block sizes, complementary minors and constant-pivot cancellation over Q.')
