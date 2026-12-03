"""Exact first derivatives of both contact-quartic conditions at the five-frame.

The 125 pivot columns fix a normalization of the unique quartic. Finite-field
arithmetic only selects candidate pivots. Every rank and identity used in the
conclusions is verified over the rationals.
"""
from dataclasses import dataclass
from itertools import combinations, combinations_with_replacement
from math import lcm

from flint import fmpq, fmpq_mat
import numpy as np

from verify_finite_square_chart import frame, products
from verify_octic_double_defect_link_quartic import reduce_mod


MON = tuple(combinations_with_replacement(range(6), 4))


def fmat(array):
    """Convert an integer or FLINT-rational array to an exact dense matrix."""
    array = np.asarray(array, dtype=object)
    values = [x if isinstance(x, fmpq) else int(x) for x in array.flat]
    return fmpq_mat(*array.shape, values)


def subset(matrix, rows, columns):
    return fmpq_mat([[matrix[i, j] for j in columns] for i in rows])


def echelon(matrix):
    reduced, rank = matrix.rref()
    pivots = [next(j for j in range(reduced.ncols()) if reduced[i, j])
              for i in range(rank)]
    return reduced, pivots


def pivotcols(matrix):
    return echelon(matrix)[1]


def nullspace(matrix):
    reduced, pivots = echelon(matrix)
    free = [i for i in range(matrix.ncols()) if i not in pivots]
    result = fmpq_mat(matrix.ncols(), len(free))
    for k, j in enumerate(free):
        result[j, k] = 1
        for i, c in enumerate(pivots):
            result[c, k] = -reduced[i, j]
    return result


def markers(vector):
    """Affine projective chart fixing the first nonzero coordinate."""
    fixed = np.flatnonzero(vector)[0]
    return [i for i in range(4) if i != fixed]


def nodes(y):
    """Fifteen quartic interpolation nodes in a fixed complement to the line y."""
    result = np.zeros((15, 4), dtype=np.int64)
    result[:, markers(y)] = [(1, i, j) for i in range(5) for j in range(5-i)]
    return result


def monomials(values):
    assert int(np.max(np.abs(values)))**4 < 2**63
    return np.array([values[:, word].prod(axis=1) for word in MON]).T


def jacobian(T, x, y):
    left = np.einsum('mij,j->mi', T, y)
    right = np.einsum('mij,i->mj', T, x)
    return fmat(np.column_stack((left[:, markers(x)], right[:, markers(y)])))


def differential(T, x, y, F):
    """Differentiate all fifteen local equations in all 96 tensor directions."""
    perturbation = np.kron(np.eye(6, dtype=int), np.outer(x, y).reshape(1, 16))
    point_changes = -jacobian(T, x, y).solve(fmat(perturbation))
    dx = np.full((4, 96), fmpq(0), dtype=object)
    dx[markers(x), :] = np.array(point_changes.tolist(), dtype=object)[:3, :]
    rows = []
    for z in nodes(y):
        value = np.einsum('mij,i,j->m', T, x, z)
        gradient = [fmpq(0) for _ in range(6)]
        for coefficient, word in zip(F, MON):
            if coefficient:
                for position, variable in enumerate(word):
                    a, b, c = word[:position] + word[position+1:]
                    gradient[variable] += coefficient * int(value[a]*value[b]*value[c])
        movement = fmat(np.einsum('mij,j->mi', T, z)) * fmat(dx)
        movement += fmat(np.kron(np.eye(6, dtype=int), np.outer(x, z).reshape(1, 16)))
        rows.append((fmpq_mat(1, 6, gradient) * movement).tolist()[0])
    return rows


def frame_tensor():
    left, right = frame()
    basis = []
    for column in products(left, right).nullspace():
        denominator = lcm(*(int(a.q) for a in column))
        basis.append([int(a*denominator) for a in column])
    tensor = np.array(basis, dtype=np.int64).reshape(6, 4, 4)
    marks = [(np.array(left[i, :], dtype=int).ravel(), np.array(right[i, :], dtype=int).ravel())
             for i in range(left.rows)]
    assert len(marks) == 20 and np.array_equal(tensor, tensor.transpose(0, 2, 1))
    assert all(not np.any(np.einsum('mij,i,j->m', tensor, x, y)) for x, y in marks)
    return tensor, marks


def skew_normals(tensor, mismatch):
    skew = []
    for m in range(6):
        for i, j in combinations(range(4), 2):
            vector = np.zeros_like(tensor)
            vector[m, i, j] = 1
            vector[m, j, i] = -1
            skew.append(vector.ravel())
    skew = fmat(np.array(skew).T)
    tangent = skew * nullspace(mismatch * skew)

    # Infinitesimal, opposite basis changes on the two four-dimensional inputs.
    orbit = []
    for i in range(4):
        for j in range(4):
            vector = np.zeros_like(tensor)
            vector[:, i, :] = tensor[:, j, :]
            orbit.append((vector-vector.transpose(0, 2, 1)).ravel())
    orbit = fmat(np.array(orbit).T)
    assert tangent.ncols() == 21 and orbit.rank() == 15 and (mismatch * orbit).rank() == 0
    combined = fmat(np.column_stack((orbit.tolist(), tangent.tolist())))
    extra = [j-orbit.ncols() for j in pivotcols(combined) if j >= orbit.ncols()]
    assert len(extra) == 6
    return subset(tangent, range(96), extra)


@dataclass
class FirstOrder:
    T: np.ndarray
    marks: list
    F: list
    D: np.ndarray
    cols: list
    rows: list
    actions: fmpq_mat
    values: np.ndarray
    evaluation: fmpq_mat
    image: fmpq_mat
    pivot_inverse: fmpq_mat


def first_order():
    tensor, marks = frame_tensor()
    values = np.vstack([np.einsum('mij,i,zj->zm', tensor, x, nodes(y)) for x, y in marks])
    evaluations = monomials(values)
    columns = reduce_mod(evaluations)[1]
    rows = reduce_mod(evaluations[:, columns].T)[1]
    assert len(columns) == len(rows) == 125
    free, = [j for j in range(126) if j not in columns]
    matrix = fmat(evaluations)
    image = fmat(evaluations[:, columns])
    pivot_inverse = fmat(evaluations[np.ix_(rows, columns)]).inv()
    normalized = -pivot_inverse * fmat(evaluations[rows, free, None])
    quartic = [fmpq(0) for _ in MON]
    quartic[free] = fmpq(1)
    for i, c in enumerate(columns):
        quartic[c] = normalized[i, 0]
    assert (matrix * fmpq_mat(126, 1, quartic)).rank() == 0

    actions = fmpq_mat([row for x, y in marks for row in differential(tensor, x, y, quartic)])
    quartic_change = -pivot_inverse * subset(actions, rows, range(96))
    assert (actions + image*quartic_change).rank() == 0
    transpose = np.arange(96).reshape(6, 4, 4).transpose(0, 2, 1).ravel().tolist()
    opposite = subset(actions, range(300), transpose)
    assert (opposite + image*subset(quartic_change, range(125), transpose)).rank() == 0
    mismatch = opposite - actions
    assert mismatch.rank() == 15
    directions = skew_normals(tensor, mismatch)
    assert (quartic_change * directions).rank() == 0
    print('Five-frame over Q: contact rank 125; left/right/shared tangent ranks 0, 0, 15; '
          'skew tangent and orbit dimensions 21, 15.')
    return FirstOrder(tensor, marks, quartic,
                      np.array(directions.transpose().tolist(), dtype=object).reshape(6, 6, 4, 4),
                      columns, rows, actions, values, matrix, image, pivot_inverse)


if __name__ == '__main__':
    first_order()
