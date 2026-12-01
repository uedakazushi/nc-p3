"""Reconstruct the nodal commutator and its skew multiplier on every certified branch pair."""
import numpy as np
from verify_sectional_seventeen_nodal_cubic_direction_incidence import (
    P, QUADS, chart, combine, kernel, matrix, multiply, symmetric_solutions,
)


def multiplication(w, y, extra):
    products = [multiply(f, g) for f in y for g in w]
    other = [multiply(f, z) for z in extra for f in y]
    rows = [[f.get(k, 0) for f in products+other] for k in sorted(set().union(*products, *other))]
    reduced, pivots = matrix(rows).rref()
    assert pivots == tuple(range(16))
    coeff = reduced.to_list()
    # Axes are the input variable, the output kernel coordinate, and the input kernel coordinate.
    return [
        np.array([[[int(coeff[4*b+j][16+4*i+a]) for b in range(4)] for a in range(4)]
                  for j in range(4)]) for i in range(len(extra))]


def commutator_coefficients(a, b):
    coeff = []
    for i, j in QUADS:
        block = a[i] @ b[j] - b[i] @ a[j]
        if i != j:
            block += a[j] @ b[i] - b[j] @ a[i]
        coeff.append(block % P)
    return np.stack(coeff, axis=2)


def verify():
    for cone in (False, True):
        for slope, meeting in [(3, False), (3, True), (int(not cone), False)]:
            w, h, y, jets = chart(cone, slope, meeting)
            _, pivots = matrix([[f[k] for f in w+h] for k in sorted(w[0])]).rref()
            assert pivots[:4] == (0, 1, 2, 3) and len(pivots) == 6
            extra = [(w+h)[i] for i in pivots[4:]]
            for t in (97, 371):
                for u in (518, 606):
                    directions = [[(x+v*z) % P for x, z in zip(a, b)]
                                  for v, a, b in [(t, *jets[:2]), (u, *jets[2:])]]
                    yy = [combine(c, y) for c in kernel(directions, 6)]
                    comm = commutator_coefficients(*multiplication(w, yy, extra))
                    solutions = symmetric_solutions(w, yy)
                    assert len(solutions) == 1
                    v = solutions[0]
                    blocks = dict(zip(QUADS, np.array(v).reshape((10, 10))))
                    n = np.array([[blocks[tuple(sorted((a, b)))] for b in range(4)] for a in range(4)])
                    # Solve C N = [A,B] as polynomial identities on the entire input space.
                    system = matrix(np.concatenate([n.reshape(4, 40).T, comm.reshape(4, 40).T], axis=1).tolist())
                    reduced, pivots = system.rref()
                    assert pivots == (0, 1, 2, 3)
                    c = np.array([[int(v) for v in row[4:]] for row in reduced.to_list()[:4]]).T
                    assert not np.any((c+c.T) % P)
                    assert matrix(c.tolist()).rank() == 4
    print("All 24 conductor choices: full multiplication rank and invertible skew commutator multiplier.")


if __name__ == "__main__":
    verify()
