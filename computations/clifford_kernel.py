"""Exact tangent calculations for the two-vertex modules on a double solid.

The two loops Z commute with the four arrows x,y,a,b between the vertices.
The two relations xy*+yx*=2Z^m at opposite vertices are read as
xb+ya=2Z_0^m and bx+ay=2Z_1^m. Matrices act on columns.
"""

from dataclasses import dataclass
from itertools import product

from sympy import SparseMatrix, ZZ, zeros
from sympy.polys.matrices import DomainMatrix


@dataclass(frozen=True)
class Check:
    width: int
    index: int
    vertices: tuple[int, int]
    end: int
    ext1: int
    coefficient: int


def jordan(m):
    """Multiplication by z in C[z]/z^m, in increasing order of powers."""
    if m < 1:
        raise ValueError("width must be positive")
    return SparseMatrix(m, m, {(i+1, i): 1 for i in range(m-1)})


def points(m, j, swap=False):
    if j < 0:
        raise ValueError("the ordered basis uses j>=0")
    loop = jordan(m)
    d, e = m*(j+1), m*j
    x = SparseMatrix(d, e, {(i, i): 1 for i in range(e)})
    y = SparseMatrix(d, e, {(i+m, i): 1 for i in range(e)})
    z0 = SparseMatrix.diag(*([loop]*(j+1)))
    z1 = SparseMatrix.diag(*([loop]*j))
    a = b = SparseMatrix(e, d, {})
    return (z1, z0, a, b, x, y) if swap else (z0, z1, x, y, a, b)


def paths(m):
    for i in range(2):
        x = 2 + 2*i
        y = x+1
        a = 2 + 2*(1-i)
        b = a+1
        for f in [x, y]:
            yield [(1, (i, f)), (-1, (f, 1-i))]
        yield [(1, (x, b)), (1, (y, a)), (-2, (i,)*m)]


def products(matrices, word):
    u = matrices[word[0]]
    for i in word[1:]:
        u = u * matrices[i]
    return u


def relations(m, matrices):
    return [sum((c * products(matrices, w) for c, w in eq[1:]),
                eq[0][0] * products(matrices, eq[0][1])) for eq in paths(m)]


def differential(m, matrices):
    """Linearized relations. Each term is a left and right product on dM."""
    starts = []
    cols = 0
    for a in matrices:
        starts.append(cols)
        cols += len(a)
    rows = 0
    entries = {}
    for eq in paths(m):
        first, last = eq[0][1][0], eq[0][1][-1]
        size = matrices[first].rows, matrices[last].cols
        for coeff, word in eq:
            for pos, f in enumerate(word):
                left = (products(matrices, word[:pos]) if pos
                        else SparseMatrix.eye(size[0]))
                right = (products(matrices, word[pos+1:]) if pos+1 < len(word)
                         else SparseMatrix.eye(size[1]))
                for (i, k, u), (l, j, v) in product(left.row_list(), right.row_list()):
                    ij = rows+i*size[1]+j, starts[f]+k*matrices[f].cols+l
                    entries[ij] = entries.get(ij, 0) + coeff*u*v
        rows += size[0]*size[1]
    return DomainMatrix.from_dok({ij: ZZ(int(v)) for ij, v in entries.items() if v},
                                 (rows, cols), ZZ)


def end_dimension(matrices):
    d, e = matrices[0].rows, matrices[1].rows
    starts = [0, d*d]
    rows = 0
    entries = {}
    for a, (i, j) in zip(matrices, [(0,0), (1,1), (0,1), (0,1), (1,0), (1,0)]):
        for k, l, value in a.row_list():
            for h in range(a.rows):
                ij = rows+h*a.cols+l, starts[i]+h*a.rows+k
                entries[ij] = entries.get(ij, 0) + value
            for h in range(a.cols):
                ij = rows+k*a.cols+h, starts[j]+l*a.cols+h
                entries[ij] = entries.get(ij, 0) - value
        rows += len(a)
    cols = d*d+e*e
    commutators = DomainMatrix.from_dok(
        {ij: ZZ(int(v)) for ij, v in entries.items() if v}, (rows, cols), ZZ)
    return cols - commutators.rank()


def check(m, j, swap=False):
    matrices = points(m, j, swap)
    assert all(a == zeros(*a.shape) for a in relations(m, matrices))
    d, e = matrices[0].rows, matrices[1].rows
    end = end_dimension(matrices)
    jac = differential(m, matrices)
    tangent = jac.shape[1]-jac.rank()
    ext = tangent - (d*d+e*e-end)
    return Check(m, j, (d, e), end, ext, (d+e)**2//m)


if __name__ == "__main__":
    for m, j in product(range(1, 5), range(4)):
        for swap in (False, True):
            result = check(m, j, swap)
            assert result.end == m and result.ext1 == 0
            assert result.coefficient == m*(2*j+1)**2
            print(result)
