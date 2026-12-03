"""Twenty contact planes impose 125 conditions on quartics in six variables.

All entries are evaluated by integer arithmetic modulo 1009. The four input
quadrics and degree-four interpolation nodes below have rational lifts.
"""
from itertools import combinations, combinations_with_replacement

import numpy as np


from verify_finite_edge_contact_quartics import PRIME, monomials, plane_equations, reduce_mod

PAIRS = list(combinations(range(4),2))
# The ith relation is x_i^2 plus this row times (x_0x_1,...,x_2x_3).
COEFFICIENTS = [[1,-1,-3,2,-6,-2], [3,-1,4,2,6,6],
                [4,-4,-6,-4,-1,6], [-1,-1,-1,-5,3,3]]


def complete_intersection_check():
    terms = list(combinations_with_replacement(range(4),5))
    cubics = list(combinations_with_replacement(range(4),3))
    equations = np.zeros((4*len(cubics),len(terms)),dtype=np.int64)
    for i in range(4):
        for j,monomial in enumerate(cubics):
            row = equations[i*len(cubics)+j]
            row[terms.index(tuple(sorted(monomial+(i,i))))] = 1
            for k,pair in enumerate(PAIRS):
                row[terms.index(tuple(sorted(monomial+pair)))] = COEFFICIENTS[i][k]
    assert len(reduce_mod(equations)[1]) == 56


def main():
    complete_intersection_check()
    multiplication = np.zeros((6,4,4),dtype=np.int64)
    for k,(i,j) in enumerate(PAIRS):
        multiplication[k,i,j] = multiplication[k,j,i] = 1
    for i in range(4):
        multiplication[:,i,i] = -np.array(COEFFICIENTS[i])

    nodes = np.array([(1,i,j,k) for i in range(5) for j in range(5-i)
                      for k in range(5-i-j)],dtype=np.int64)
    assert len(reduce_mod(monomials(nodes,4))[1]) == 35
    conditions = plane_equations(multiplication,nodes,nodes)
    assert conditions.shape == (700,126)
    assert len(reduce_mod(conditions)[1]) == 125
    # Five-frame CI with all twenty ordered factors over Q.
    from verify_finite_square_chart import frame, products
    left, right = frame()
    relations = products(left,right).nullspace()
    def residue(value):
        return int(value.p)*pow(int(value.q),-1,PRIME) % PRIME
    frame_product = np.array([[residue(c) for c in relation] for relation in relations],
                             dtype=np.int64).reshape(6,4,4)
    assert len(reduce_mod(plane_equations(frame_product,nodes,nodes))[1]) == 125
    print('PASS: A_5=0; 15 independent quartic minors; contact condition rank 125 of 126 modulo 1009.')


if __name__ == '__main__':
    main()
