"""Unit minors at the smooth elliptic quintic, i sent to 19 modulo 181.

The Schur differential rank is also verified over Q(i). The proof of finite generization and
the identification of the ambient component are in quintic_excess_directions.
"""
from itertools import combinations_with_replacement, product
from flint import nmod_mat
from verify_elliptic_quintic_as import complex_rref, frobenius, projection, root_relations, residue
from verify_elliptic_quintic_overlaps import IMAGINARY, PRIME, POINTS, project, add
from verify_external_finite_window import linear_certificate


def tensor(a, b):
    return [int(x)*int(y) % PRIME for x in a for y in b]


def null(matrix):
    basis, count = matrix.nullspace()
    return [[int(basis[i, j]) for i in range(basis.nrows())] for j in range(count)]


def rank(rows):
    return nmod_mat(rows, PRIME).rank()


def verify():
    assert PRIME == 181 and IMAGINARY == 19
    w = [residue(x) for x in frobenius(root_relations())]
    bounds = linear_certificate(dict(prime=PRIME, tensor=w))
    assert bounds['adjacent_ranks'] == [6, 6]
    assert bounds['opposite_rank_lower_bound'] == 16
    assert bounds['affine_orbit_dimension_lower_bound'] == 61
    # The graded tensor is cyclic. Pull back the second cut by one rotation.
    cut = nmod_mat(16, 16, w, PRIME)
    rows = []
    for a, b in product(null(cut.transpose()), null(cut)):
        row = tensor(a, b)
        rows.extend([row, [row[4*(j % 64)+j//64] for j in range(256)]])
    assert len(rows) == 200 and rank(rows) == 179
    unit = [[int(i == j) for i in range(4)] for j in range(4)]
    for point in POINTS[:28]:
        left = project(point)
        right = [u*v % PRIME for u, v in zip(project(add(point, (1, 0))),
                                               (1, -1, -IMAGINARY, IMAGINARY))]
        pair = tensor(left, right)
        assert (nmod_mat([pair], PRIME)*cut).rank() == 0
        jac = nmod_mat([tensor(left, e) for e in unit] +
                       [tensor(e, right) for e in unit], PRIME)*cut
        assert jac.rank() == 5
        test = next(v for v in null(jac) if (cut*nmod_mat(16, 1, v, PRIME)).rank())
        rows.append(tensor(pair, test))
    assert rank(rows) == 195
    # For the evaluation rank, independent changes of frame have no effect.
    four = []
    for point in POINTS:
        a, b, c, d = [project(add(point, q))
                      for q in (None, (1, 0), (0, 0), (PRIME-1, 0))]
        four.append(tensor(tensor(a, b), tensor(c, d)))
    assert rank(four) == 20
    print("PASS: F181, i=19, cuts 6,6,16, orbit 61, Schur 179, combined 195, evaluation 20")


def pivot_columns(matrix):
    reduced, count = matrix.rref()
    return [next(i for i in range(matrix.ncols()) if reduced[j, i])
            for j in range(count)]


def quadratic_test():
    top = frobenius(root_relations())
    cut = [top[16*i:16*i+16] for i in range(16)]
    left, _ = projection(list(zip(*cut)))
    right, _ = projection(cut)
    equations = []
    for i, j in product(range(10), repeat=2):
        row = [a[i]*b[j] for a, b in product(left, right)]
        equations.extend([row, [row[4*(u % 64)+u//64] for u in range(256)]])
    assert len(complex_rref(equations)) == 179

    def reduce_matrix(rows):
        return nmod_mat([[residue(x) for x in row] for row in rows], PRIME)

    linear = reduce_matrix(equations)
    assert linear.rank() == 179
    w = [residue(x) for x in top]
    words = list(product(range(4), repeat=4))
    index = {word: i for i, word in enumerate(words)}
    orbit = nmod_mat([
        [w[index[q[:slot]+(b,)+q[slot+1:]]] if q[slot] == a else 0
         for slot, a, b in product(range(4), repeat=3)] for q in words], PRIME)
    assert orbit.rank() == 61 and (linear*orbit).rank() == 0
    gauge = [[int(i == j) for i in range(256)] for j in pivot_columns(orbit.transpose())]
    normal = null(nmod_mat(linear.tolist()+gauge, PRIME))
    assert len(normal) == 16

    def select(indices):
        return nmod_mat([[int(i == j) for j in range(16)] for i in indices], PRIME)

    matrix = reduce_matrix(cut)
    a = select(pivot_columns(matrix.transpose()))
    b = select(pivot_columns(matrix)).transpose()
    inverse = b*(a*matrix*b).inv()*a
    u, v = reduce_matrix(left).transpose(), reduce_matrix(right)
    assert u.rank() == v.rank() == 10 and (u*matrix).rank() == (matrix*v).rank() == 0

    def quadratic(row):
        # Common sign is immaterial. Interleave the two sets of 100 rows.
        rotated = [row[64*l+16*i+4*j+k] for i, j, k, l in words]
        output = []
        for vector in (row, rotated):
            block = nmod_mat(16, 16, vector, PRIME)
            output.append((u*block*inverse*block*v).entries())
        return [int(x) for pair in zip(*output) for x in pair]

    squares = [quadratic(vector) for vector in normal]
    polar = []
    for i, j in combinations_with_replacement(range(16), 2):
        column = quadratic([(x+y) % PRIME for x, y in zip(normal[i], normal[j])])
        polar.append([(x-y-z) % PRIME for x, y, z in zip(column, squares[i], squares[j])])
    obstruction = nmod_mat(null(linear.transpose()), PRIME)*nmod_mat(polar, PRIME).transpose()
    assert obstruction.rank() == 16
    print("PASS: Q(i) rank 179, F181 transverse dimension 16, 136 polar columns, obstruction rank 16")


if __name__ == '__main__':
    verify()
    quadratic_test()
