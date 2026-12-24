"""Slope bounds and the twenty degree-six pencils in a Weyl section."""
from itertools import combinations, product

import sympy as sp
from flint import nmod_mat

from product_sections import POLAR, symmetric_forms


def splits(total, length):
    """Ordered partitions into a fixed number of positive parts."""
    for cuts in combinations(range(1, total), length-1):
        yield tuple(y-x for x, y in zip((0, *cuts), (*cuts, total), strict=True))


def square_bound(n):
    if n < 1:
        raise ValueError("positive degree required")
    if n <= 5:
        return -2
    if n <= 9:
        return 0
    if n <= 11:
        return 4
    return 2*(n*n//40)


def maxima(r, limit):
    """Maximize the numerical upper bound for d plus the third Mukai entries."""
    result = {}
    for size in range(1, r+1):
        for ranks in splits(r, size):
            scores = {}
            for degrees in splits(20, size):
                if degrees[-1] < 6 or any(
                    degrees[j]*ranks[j+1] < degrees[j+1]*ranks[j] for j in range(size-1)
                ):
                    continue
                u = min(limit, 20-degrees[0]) if ranks[0] == 1 else limit
                total = sum((square_bound(n)+2)//(2*a)
                            for n, a in zip(degrees, ranks, strict=True))
                scores[degrees] = u+total
            if scores:
                best = max(scores.values())
                result[ranks] = best, sorted(k for k, v in scores.items() if v == best)
    return result


def monomials(n, degree):
    for row in splits(degree+n, n):
        yield tuple(x-1 for x in row)


def cubics(forms):
    z = sp.symbols("u:5")
    matrix = sum((x*f for x, f in zip(z, forms, strict=True)), sp.zeros(4))
    return [sp.Poly(matrix.minor_submatrix(i, j).det(), *z, domain=sp.ZZ)
            for i, j in product(range(4), repeat=2)]


def quotient_dual(equations, degree, p):
    """Dual basis of a graded piece modulo the sixteen cubics."""
    if not sp.isprime(p) or degree < 3:
        raise ValueError("prime and degree at least three required")
    indices = {m: i for i, m in enumerate(monomials(5, degree))}
    rows = []
    for f in equations:
        for u in monomials(5, degree-3):
            row = [0]*len(indices)
            for m, c in f.terms():
                row[indices[tuple(i+j for i, j in zip(m, u, strict=True))]] = int(c)
            rows.append(row)
    matrix, n = nmod_mat(rows, p).nullspace()
    return [[int(matrix[i, j]) for j in range(n)] for i in range(len(indices))]


def multiply(basis, degree, linear, p):
    """Rows indexed by source monomials, columns by the target dual basis."""
    indices = {m: i for i, m in enumerate(monomials(5, degree))}
    if len(linear) != 5 or len(basis) != len(indices):
        raise ValueError("wrong number of variables or wrong degree")
    rows = []
    for m in monomials(5, degree-1):
        shifts = [indices[tuple(j+int(k == t) for t, j in enumerate(m))]
                  for k in range(5)]
        rows.append([sum(x*basis[j][i] for x, j in zip(linear, shifts, strict=True))
                     for i in range(len(basis[0]))])
    return nmod_mat(rows, p)


def weyl_test(p=1009):
    equations = cubics([POLAR, *symmetric_forms()])
    pieces = [quotient_dual(equations, d, p) for d in (3, 4, 5)]
    dimensions = [len(basis[0]) for basis in pieces]
    den, num, skew = [multiply(pieces[-1], 5, form, p)
                      for form in ((1, 2, 3, 4, 5), (3, 0, 5, 2, 1), (1, 0, 0, 0, 0))]
    rows, rank = den.transpose().rref()
    if rank != dimensions[-1]:
        raise ValueError("chosen hyperplane does not give a surjection")
    pivots = [next(i for i in range(rows.ncols()) if rows[j, i]) for j in range(rank)]

    def square(matrix):
        return nmod_mat([[int(matrix[i, j]) for j in range(matrix.ncols())]
                         for i in pivots], p)

    operator = square(den).inv()*square(num)
    if den*operator != num:
        raise ArithmeticError("inconsistent action of the linear ratio")
    f = operator.charpoly()
    return dimensions, rank, f.gcd(f.derivative()).degree(), skew.rank()


if __name__ == "__main__":
    for r, limit in ((3, 9), (4, 10)):
        scores = maxima(r, limit)
        print({k: v for k, (v, _) in scores.items()})
        print({k: rows for k, (v, rows) in scores.items() if v >= r+10})
    print("Weyl", weyl_test())
