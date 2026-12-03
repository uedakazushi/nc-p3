"""Compute restricted quadratic minors and the intrinsic quartic pencil on three windows."""
from itertools import combinations

import numpy as np

from verify_finite_edge_contact_quartics import PRIME, monomials, reduce_mod
from verify_full_rank_single_edge_reconstruction import residue
from verify_klein_elliptic_completion import rational_example
from verify_reversible_edge_contact_threshold import elliptic_edge_basis
from verify_single_edge_curve_quartic import check_basis
from verify_unrestricted_doublet_deformations import exchange, symmetric_example


def relation_matrices(cut):
    return np.array([[residue(entry) for entry in col] for col in cut.columnspace()],
                    dtype=np.int64).reshape(6, 4, 4)


def minor_rank(basis):
    directions = np.eye(6, dtype=np.int64)
    # Values on these 21 vectors recover the coefficient of each monomial by polarization.
    points = list(directions) + [directions[a] + directions[b] for a, b in combinations(range(6), 2)]
    matrices = np.einsum('pa,aij->pij', points, basis) % PRIME
    pairs = list(combinations(range(4), 2))
    values = [(matrices[:, i, k] * matrices[:, j, l] - matrices[:, i, l] * matrices[:, j, k]) % PRIME
              for i, j in pairs for k, l in pairs]
    return len(reduce_mod(np.array(values))[1])


def main():
    points = np.random.default_rng(9353).integers(PRIME, size=(56, 6))
    cubics = monomials(points, 3)
    assert len(reduce_mod(cubics)[1]) == 56
    t, _, reverse = rational_example()
    r = symmetric_example()
    other = exchange(r)
    for edge in (t, reverse, t.T, reverse.T, r, other, r.T, other.T):
        assert minor_rank(relation_matrices(edge)) == 21
    basis = elliptic_edge_basis()
    for edge in (basis, basis.transpose(0, 2, 1)):
        assert minor_rank(edge) == 20
        assert check_basis(edge, points, cubics) == 124
    print('PASS: no Gram at eight main-branch edges; a single Gram and a quartic pencil on the elliptic example.')


if __name__ == '__main__':
    main()
