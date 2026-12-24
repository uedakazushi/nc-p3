"""Exact section and incidence maps for Steiner bundles on projective three-space.

A system is a sequence of ten bilinear forms, each given as a 4 by 4 matrix.
All bases in the prolongation calculation use symmetric arrays of coefficients.
"""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

INDEX = range(4)
PAIRS = list(combinations_with_replacement(INDEX, 2))
TRIPLES = list(combinations_with_replacement(INDEX, 3))


def unit(i, j):
    matrix = sp.zeros(4)
    matrix[i, j] = 1
    return matrix


def quantum(parameter):
    """A common coefficient on all ordered upper triangular products."""
    q = sp.sympify(parameter)
    if not q.is_Rational or not q:
        raise ValueError("use a nonzero rational number")
    return [unit(i, i) for i in INDEX] + [
        unit(i, j)+q*unit(j, i) for i, j in combinations(INDEX, 2)
    ]


def web_system(web):
    if len(web) != 4 or any(m.shape != (4, 4) or m.T != m for m in web):
        raise ValueError("expected a quaternary symmetric web")
    return [unit(i, j)-unit(j, i) for i, j in combinations(INDEX, 2)] + list(web)


def cyclic_web(coefficient):
    """Four quadrics x_i^2 + 2*coefficient*x_(i+1)*x_(i+2), cyclically."""
    return [unit(i, i)+coefficient*(unit((i+1) % 4, (i+2) % 4)
                                    + unit((i+2) % 4, (i+1) % 4)) for i in INDEX]


def spans_quintics(web):
    """For four quadrics: the degree five part of the quotient vanishes."""
    web_system(web)
    rows = list(combinations_with_replacement(INDEX, 5))
    matrix = sp.zeros(len(rows), 4*len(TRIPLES))
    for column, (q, mon) in enumerate(product(web, TRIPLES)):
        for (a, b), c in q.todok().items():
            matrix[rows.index(tuple(sorted(mon+(a, b)))), column] += c
    return matrix.to_DM().rank() == len(rows)


def _checked(system):
    if len(system) != 10 or any(m.shape != (4, 4) for m in system):
        raise ValueError("expected ten four by four forms")
    rows = sp.Matrix([list(m) for m in system])
    if rows.to_DM().rank() != 10:
        raise ValueError("dependent bilinear forms")
    return rows


def prolongation(system):
    """The 100 by 80 map whose kernel computes H^0(wedge^3 F(-2))."""
    _checked(system)
    matrix = sp.zeros(100, 80)
    for row, (pair, form) in enumerate(product(PAIRS, system)):
        for (i, j), scalar in form.todok().items():
            triple = tuple(sorted(pair+(i,)))
            matrix[row, 4*TRIPLES.index(triple)+j] += scalar
    return matrix


def normal_rank(system):
    """Differentiate the determinantal condition at a point of nullity one.

    Each form can vary independently. Changing its representative by an
    element of the system annihilates the chosen kernel vector.
    """
    matrix = prolongation(system)
    basis = matrix.to_DM().nullspace()
    if basis.shape[0] != 1:
        raise ValueError("the kernel should be a line")
    f = list(basis.to_Matrix())
    change = sp.zeros(100, 160)
    for p, pair in enumerate(PAIRS):
        for i, j in product(INDEX, repeat=2):
            index = 4*TRIPLES.index(tuple(sorted(pair+(i,))))+j
            for k in range(10):
                change[10*p+k, 16*k+4*i+j] = f[index]
    return matrix.row_join(change).to_DM().rank()-79


def incidence(first, second):
    """(h^1, h^2) for the two bundles using their common second position."""
    a = _checked(first)
    b = _checked([form.T for form in second])
    rows = sp.kronecker_product(a, sp.eye(4)).col_join(
        sp.kronecker_product(sp.eye(4), b))
    rank = rows.to_DM().rank()
    return 80-rank, 64-rank


def second_powers(system):
    """Return h^2 of the second exterior and symmetric powers of E, twisted by -1."""
    _checked(system)
    dimensions = []
    for sign in (1, -1):
        forms = [unit(i, j)+sign*unit(j, i) for i, j in combinations(INDEX, 2)]
        if sign == 1:
            forms += [unit(i, i) for i in INDEX]
        # A three-letter overlap with prescribed outer symmetry must lie in
        # R tensor A. The other inclusion follows by flipping the end letters.
        matrix = sp.zeros(40, 4*len(forms))
        for col, (q, b) in enumerate(product(forms, INDEX)):
            for (i, k), c in q.todok().items():
                for j, m in enumerate(system):
                    matrix[10*k+j, col] += c*m[i, b]
        dimensions.append(len(forms)*4-matrix.to_DM().rank())
    return tuple(dimensions)
