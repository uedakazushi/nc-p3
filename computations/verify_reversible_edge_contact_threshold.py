"""A reduced rank-eight elliptic window where either contact condition has codimension 16."""
from itertools import combinations, combinations_with_replacement

import numpy as np
import sympy as sp

from verify_elliptic_reversible_pencil import quadrics
from verify_finite_edge_contact_quartics import PRIME, determinant_mod, monomials, reduce_mod
from verify_full_rank_single_edge_reconstruction import residue
from verify_single_edge_contact_tangent import check


def check_reduced_edge(tensor):
    nodes = np.array([(1,i,j,k) for i in range(5) for j in range(5-i)
                      for k in range(5-i-j)], dtype=np.int64)
    # Change projective chart to separate all twenty roots in one coordinate.
    change = np.random.default_rng(838).integers(1,50,size=(4,4))
    assert determinant_mod(change)
    tensor = np.einsum('mij,ik->mkj',tensor,change) % PRIME
    evaluations = np.einsum('mij,xi->xmj',tensor,nodes) % PRIME
    minors = np.array([[determinant_mod(matrix[list(rows)]) for rows in combinations(range(6),4)]
                       for matrix in evaluations], dtype=np.int64)
    interpolation = monomials(nodes,4)
    reduced, pivots = reduce_mod(np.column_stack((interpolation, np.eye(35,dtype=np.int64))))
    assert list(pivots) == list(range(35))
    coefficients = reduced[:,35:] @ minors % PRIME

    a,b,c = sp.symbols('a b c')
    words = combinations_with_replacement(range(4),4)
    forms = [sp.prod((1,a,b,c)[i] for i in word) for word in words]
    equations = [sum(int(v)*m for v,m in zip(col,forms)) for col in coefficients.T]
    graded = sp.groebner(equations,a,b,c,modulus=PRIME,order='grevlex')
    lex = [f.as_expr() for f in graded.fglm('lex').polys]
    assert [sp.LM(f,a,b,c) for f in lex] == [a,b,c**20]
    assert sp.gcd(lex[-1],sp.diff(lex[-1],c),modulus=PRIME) == 1


def elliptic_edge_basis():
    other_points = sp.Matrix([[1,6,-8,-14],[-5,-2,-14,-4],[-3,9,-15,-3],[1,-11,-15,10]])
    x = sp.eye(4).col_join(other_points)
    y = sp.Matrix.hstack(*x.T.nullspace())
    assert all(x[list(rows),:].det() for rows in combinations(range(8),4))
    xx, left_invariant = quadrics(x)
    yy, right_invariant = quadrics(y)
    assert left_invariant == right_invariant
    mixed = sp.Matrix.hstack(*(x[:,i].multiply_elementwise(y[:,j]) for i in range(4) for j in range(4)))
    section = (1,2,3,4,5,6,7,-28)
    assert sum(section) == 0 and mixed.rank() == 7
    trace = sp.diag(*(sp.Rational(1,a) for a in section))
    gram = mixed.T*trace*mixed
    assert gram.rank() == 6 and (xx.T*trace*yy).rank() == 8
    basis = np.array([[residue(c) for c in col] for col in gram.columnspace()],
                     dtype=np.int64).reshape(6,4,4)
    return basis


def main():
    basis = elliptic_edge_basis()
    check_reduced_edge(basis)
    assert check(basis) == (16,16,16,16,66)
    print("PASS: rational elliptic pencil, twenty simple geometric edge marks; all four tangent ranks 16.")


if __name__ == '__main__':
    main()
