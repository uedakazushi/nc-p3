"""A line specialization of the septic family and exact checks over QQ."""
from itertools import combinations, product

from flint import fmpz_mat
from sympy import Matrix, Poly, symbols

from verify_septic_bielliptic_forms import flatten_ranks, intersections, mixed_row

WORDS = list(product(range(4), repeat=4))


def cut(tensor, k):
    matrix = fmpz_mat(16, 16)
    for word, coefficient in zip(WORDS, tensor):
        i, j, l, m = word[k:] + word[:k]
        matrix[4*i+j, 4*l+m] = int(coefficient)
    return matrix


def line_specialization():
    r, s, h, x, y = variables = symbols("r s h x y")
    equations = [r*(x-y)-h*h, s*(x+y)-h*h, x*y-h*h]
    relations = []
    for i, j in combinations(range(3), 2):
        row = [0]*16
        row[4*i+j], row[4*j+i] = 1, -1
        relations.append(row)
    relations.extend(mixed_row(eq, variables) for eq in equations)
    reverse = [[row[4*j+i] for i, j in product(range(4), repeat=2)] for row in relations]
    first = intersections(relations, reverse, 2)
    second = intersections(reverse, relations, 2)
    assert len(first) == len(second) == 4
    for left, right in ((second, first), (first, second)):
        top, = intersections(left, right, 3)
        flatten_ranks(top)
    for k, rel in enumerate((relations, reverse, relations, reverse)):
        test = [row[:] for row in rel]
        if k == 3:
            test = [[(-v if j % 4 == 2 else v) for j, v in enumerate(row)] for row in rel]
        assert fmpz_mat(cut(top, k).transpose().tolist() + test).rank() == 6

    rows = []
    for k in (0, 1):
        m = cut(top, k)
        left, a = m.transpose().nullspace()
        right, b = m.nullspace()
        assert a == b == 10
        indices = [w[k:] + w[:k] for w in WORDS]
        for u, v in product(range(10), repeat=2):
            rows.append([left[4*i+j, u]*right[4*l+n, v] for i, j, l, n in indices])
    assert fmpz_mat(rows).rank() == 190


def twisted_cubic():
    x, y, z, t = variables = symbols("x y z t")
    for b, e, h, rank in [(0, 1, 0, 8), (1, 2, 3, 16)]:
        f = (1+(e*e-b*b-h*h)*x*y*z*t+b*(x*y-z*t)+e*(x*z-y*t)+h*(x*t-y*z))
        w = Poly((x-y)*(y-z)*(z-t)*(t-x)*f, *variables)
        opposite = Matrix(16, 16, [w.coeff_monomial((i, j, k, l))
                                   for i, k, j, l in WORDS])
        assert opposite.rank() == rank


if __name__ == '__main__':
    line_specialization()
    twisted_cubic()
    print("PASS: QQ, dual dimensions 4 and 1, all supports and cuts, seam,"
          " Schur rank 190, opposite ranks 8 and 16.")
