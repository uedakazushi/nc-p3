"""Exact checks for the even Clifford and anticanonical presentations."""
from itertools import combinations_with_replacement, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from reflection_discriminant import X, Z, cubic_cone


def clifford_product(left, right, values):
    """Multiply the two increasing words on orthogonal vectors, encoded by masks."""
    if not 0 <= left < 16 or not 0 <= right < 16 or len(values) != 4:
        raise ValueError("expected two four-bit words and four diagonal entries")
    swaps = sum((right & ((1 << i)-1)).bit_count()
                for i in range(4) if (left >> i) & 1)
    repeated = sp.prod(values[i] for i in range(4) if (left & right) >> i & 1)
    return (-1)**swaps*repeated, left ^ right


def volume_matrix(values):
    """The coefficient of the volume element on the even part."""
    even = [i for i in range(16) if i.bit_count() % 2 == 0]
    return sp.Matrix([[coefficient if word == 15 else 0
                       for coefficient, word in
                       (clifford_product(i, j, values) for j in even)]
                      for i in even])


def residue_on_cubic(parameter, mark):
    """Square class of minus the 2x2 minor on the plane cubic for Z=1."""
    matrix = cubic_cone(parameter, mark)[1:, 1:].subs(Z, 1)
    minor = matrix.extract([0, 2], [0, 2]).det()
    return sp.factor(-minor, X)


def cone_equations():
    """Generate 20 independent quadratic binomials in 10 variables."""
    indices = list(combinations_with_replacement(range(4), 2))
    representative = {}
    equations = []
    for i, j in combinations_with_replacement(range(10), 2):
        key = tuple(sorted(indices[i]+indices[j]))
        if key in representative:
            equations.append({(i, j): 1, representative[key]: -1})
        else:
            representative[key] = (i, j)
    return equations


def linear_syzygies(branch):
    """Return nullity and pivot columns of the span of all linear contractions.

    branch is an integral quartic expressed as a quadric on the Veronese cone.
    The eleventh coordinate is the double cover coordinate.
    """
    if any(not 0 <= i <= j < 10 or sp.sympify(c).is_Integer is not True
           for (i, j), c in branch.items()):
        raise ValueError("expected integral coefficients on sorted pairs in 0..9")
    equations = cone_equations()+[{(10, 10): 1, **{p: -a for p, a in branch.items()}}]
    cubics = list(combinations_with_replacement(range(11), 3))
    positions = {m: i for i, m in enumerate(cubics)}
    columns = {}
    for col, (var, quad) in enumerate(product(range(11), equations)):
        for ij, coefficient in quad.items():
            m = tuple(sorted(ij+(var,)))
            if coefficient:
                columns.setdefault(positions[m], {})[col] = sp.ZZ(coefficient)
    mult = DomainMatrix(columns, (len(cubics), 11*len(equations)), sp.ZZ)
    relations = mult.nullspace()
    contractions = relations.to_Matrix().reshape(11*relations.shape[0], len(equations))
    return relations.shape[0], contractions.rref()[1]
