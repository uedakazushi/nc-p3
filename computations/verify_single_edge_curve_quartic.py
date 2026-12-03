"""Recover the determinant quartic from the submaximal-minor curve in P^5."""
from itertools import combinations, combinations_with_replacement
import numpy as np
from verify_finite_edge_contact_quartics import PRIME, determinant_mod, kernel, monomials, reduce_mod
from verify_klein_elliptic_completion import rational_example
from verify_full_rank_single_edge_reconstruction import residue


def check_basis(matrices, points, cubic_evaluation):
    fibers = (points @ matrices.reshape(6,16) % PRIME).reshape(-1,4,4)
    triples = list(combinations(range(4),3))
    minors = np.array([[determinant_mod(matrix[np.ix_(rows,cols)]) for rows in triples for cols in triples]
                       for matrix in fibers], dtype=np.int64)
    assert len(reduce_mod(minors)[1]) == 16
    annihilator = kernel(minors.T).T
    cubics = list(combinations_with_replacement(range(6),3))
    quartics = list(combinations_with_replacement(range(6),4))
    projections = annihilator @ cubic_evaluation % PRIME
    conditions = np.zeros((6,len(projections),len(quartics)), dtype=np.int64)
    for j, term in enumerate(quartics):
        for i in set(term):
            derivative = list(term)
            derivative.remove(i)
            conditions[i,:,j] = term.count(i)*projections[:,cubics.index(tuple(derivative))] % PRIME
    return len(reduce_mod(conditions.reshape(-1,126))[1])


def main():
    points = np.random.default_rng(9353).integers(PRIME,size=(56,6))
    cubic_evaluation = monomials(points,3)
    assert len(reduce_mod(cubic_evaluation)[1]) == 56
    w, _, reverse = rational_example()
    from verify_unrestricted_doublet_deformations import exchange, symmetric_example
    r = symmetric_example()
    other = exchange(r)
    for edge in (w,reverse,w.T,reverse.T,r,other,r.T,other.T):
        basis = np.array([[residue(entry) for entry in col] for col in edge.columnspace()],
                         dtype=np.int64).reshape(6,4,4)
        assert check_basis(basis,points,cubic_evaluation) == 125
    print("PASS: all eight marked rank-two curves each determine their quartic uniquely.")

if __name__ == '__main__':
    main()
