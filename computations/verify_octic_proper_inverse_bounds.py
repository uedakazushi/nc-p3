"""Exact checks of isotropic hyperplane tests and genus-two budget bounds."""

from itertools import product

import sympy as sp


def inverse_gram(points, weights):
    # Evaluation of all sections of O(e-1), affine chart.
    e = len(points)
    vandermonde = sp.Matrix([[point**i for i in range(e)] for point in points])
    gram = vandermonde.T*sp.diag(*weights)*vandermonde
    t = sp.symbols("t")
    normal = sp.Matrix([t**i for i in range(e)])
    equation = sp.Poly((normal.T*gram.inv()*normal)[0], t)
    assert equation.degree() <= 2*(e-1)
    for point, weight in zip(points, weights):
        assert equation.eval(point) == sp.Rational(1, weight)


def jet_pairing():
    # Two old first jets on a split transverse slice; the constants at d agree.
    pairing = sp.Matrix([[1,0,1,0], [0,-1,0,-2], [1,0,0,0], [0,-2,0,0]])
    two_jets = sp.Matrix([[1,0,0], [1,0,0], [0,1,0], [0,0,1]])
    reference = sp.Matrix([2,3,7])
    old_gram = two_jets.T*pairing*two_jets
    value = sp.Matrix([[1,0,0]])/reference[0]
    kernel_test = 2*reference.T*old_gram-(reference.T*old_gram*reference)[0]*value
    assert kernel_test.rank() == 1
    kernel = sp.Matrix.hstack(*kernel_test.nullspace())
    assert kernel.T*old_gram*kernel == sp.zeros(2)
    # A nonzero first normal derivative pairs residue and nilpotents perfectly.
    normal_action = sp.diag(3, 5)
    assert (normal_action*pairing[:2,2:]).det() != 0


def budgets():
    allocations = [(a,b,m,n) for a,b,m,n in product(range(2),range(2),range(10),range(7))
                   if 3*a+2*b+2*m+3*n <= 19]
    assert max(2*a+2*b+m+2*n for a,b,m,n in allocations) == 13
    assert max(2*m+12*n for _,_,m,n in allocations) == 72
    combined = [(a,c,m,n) for a,c,m,n in product(range(2),range(3),range(10),range(7))
                if 2*m+3*n+3*a+c+int(c > 0) <= 19]
    assert max(2*m+12*n+8*a+4*c for a,c,m,n in combined) == 72
    assert 4*72 == 288


if __name__ == "__main__":
    inverse_gram([0,1,3], [2,-3,5])
    inverse_gram([-2,0,1,4], [7,3,-2,5])
    jet_pairing()
    budgets()
    print("PASS: inverse Gram evaluations, doubled-jet kernel, and both plane-section budgets.")
