"""Check the two outcomes of the two-window theorem over QQ."""
from itertools import product

from flint import fmpq
import sympy as sp

from finite_rank_recognition import evaluation_cubics, overlap_dimension, recognize, reduction, sparse
from verify_opposite_minor_spaces import pure_free
from verify_positive_rank_recognition import skew


def shifts(coefficients):
    result = sp.zeros(16, 16)
    for h, b, k in product(range(3), range(4), range(3)):
        for i, j in product(range(2), repeat=2):
            result[4*(h+i)+b, 4*(k+j)+2*i+j] = coefficients[12*h+3*b+k]
    return result


def check(tensor, expected, cubics):
    edges = []
    flat = tensor
    for _ in range(4):
        columns = flat.columnspace()
        assert len(columns) == 6
        edges.append([sparse(c) for c in columns])
        flat = sp.Matrix(16, 16, [flat[64*(i % 4)+i//4] for i in range(256)])
    assert flat == tensor
    dims = [overlap_dimension(edges, i) for i in range(4)]
    assert dims == expected
    ranks = [(evaluation_cubics(r).rank(), evaluation_cubics(r, True).rank())
             for r in edges]
    if cubics is not None:
        assert ranks == cubics
        for edge in edges[:2]:
            pure_free(edge)
    print("Overlaps", dims, "and cubic ranks", ranks)
    return edges


def tangency(matrices):
    # M(b)c=0 gives b. The first row of the adjugate gives the other kernel.
    t = sp.Symbol("t")
    conic = sp.Matrix([1, t, t**2])
    rows = sp.Matrix.hstack(*(m*conic for m in matrices))
    b = [(-1)**i*rows[:, [j for j in range(4) if i != j]].det().expand()
         for i in range(4)]
    matrix = sum((x*m for x, m in zip(b, matrices)), sp.zeros(3))
    kernel = [matrix.cofactor(i, 0).expand() for i in range(3)]
    for coords, degree in [(b, 6), (kernel, 10)]:
        assert max(sp.degree(v, t) for v in coords) == degree
        assert sp.gcd_list(coords) == 1
    assert (matrix*conic).expand() == sp.zeros(3, 1)
    assert (sp.Matrix([kernel])*matrix).expand() == sp.zeros(1, 3)
    equation = sp.Poly(kernel[0]*kernel[2]-kernel[1]**2, t, domain=sp.QQ)
    assert equation.degree() == 20 and sp.gcd(equation, equation.diff()).as_expr() == t
    assert equation.eval(0) == 0 and equation.diff().diff().eval(0) != 0


def paths(edges, start):
    # Quotient by all previous insertions first, then insert the last relation.
    sizes = [1, 4]
    products = [{i: fmpq(1)} for i in range(4)]
    for length in range(2, 8):
        rows = []
        for p in range(sizes[-2]):
            for relation in edges[(start+length-2) % 4]:
                row = {}
                for key, coeff in relation.items():
                    for index, x in products[4*p+key//4].items():
                        j = 4*index+key % 4
                        row[j] = row.get(j, 0)+coeff*x
                rows.append({j: c for j, c in row.items() if c})
        free, products = reduction(rows, 4*sizes[-1])
        sizes.append(len(free))
    return sizes


def double_site():
    matrices = [sp.diag(0, 1, 1),
                sp.Matrix([[0, -1, 0], [-1, -1, -1], [0, 1, -1]]),
                sp.Matrix([[0, 0, -1], [0, 0, 1], [-1, -2, 0]]),
                sp.Matrix([[1, 0, 0], [0, -2, 2], [0, 1, -1]])]
    tangency(matrices)
    tangency([m.T for m in matrices])
    tensor = shifts([matrices[j][i, k] for i, j, k in product(range(3), range(4), range(3))])
    edges = check(tensor, [4, 6, 9, 6], [(20, 20), (20, 20), (10, 20), (20, 10)])
    table = [paths(edges, i) for i in range(4)]
    assert table == [[1, 4, 10, 20, 40, 100, 220, 400],
                     [1, 4, 10, 22, 55, 121, 220, 440],
                     [1, 4, 10, 25, 55, 100, 200, 500],
                     [1, 4, 10, 22, 40, 80, 200, 440]], table
    print("One double site and 18 simple sites. Path dimensions:", table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    sparse_core = [0]*36
    for b, pairs in enumerate([[(1, 1)], [(2, 1)], [(0, 0)], [(0, 2), (2, 0)]]):
        for h, k in pairs:
            sparse_core[12*h+3*b+k] = 1
    check(shifts(sparse_core), [4, 6, 9, 6], None)
    tensor = shifts([-1, -1, -2, 1, 0, 0, -1, 0, 0, 2, -2, 0,
                     0, 1, 0, -1, -2, -1, -1, -1, 0, 2, -2, 2,
                     0, 1, 0, -1, 2, -1, -2, 2, 0, 0, -2, 0])
    check(tensor, [4, 6, 9, 6], [(20, 20), (20, 20), (10, 20), (20, 10)])
    assert recognize(tensor) == "outside-X"
    check(skew([[1]*4 for _ in range(4)]), [4]*4, [(20, 20)]*4)
    double_site()
    print("PASS: sparse specialization, exceptional pair and commutative control")
