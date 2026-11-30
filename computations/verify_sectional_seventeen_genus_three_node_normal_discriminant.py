"""Verify the normal determinant, residue-degree alternatives and quartic parity."""

from itertools import product

import sympy as sp


def normal_block():
    a,b,c,j,k,l,n,r,s,t = sp.symbols('a b c j k l n r s t')
    core = sp.Matrix([[a,b],[b,c]])
    jet = sp.Matrix([[j,k],[l,n]])
    polar = sp.Matrix([[r,s],[s,t]])
    det = core.det()
    correction = jet.T * core.adjugate() * jet
    matrix = det*polar-correction
    residual = det*polar.det()-(polar.adjugate()*correction).trace()+jet.det()**2
    assert sp.expand(matrix.det()-det*residual) == 0


def branch_degrees():
    for i,j,e,f in product(range(1,4), repeat=4):
        if i+j+e*f == 3:
            assert e == f == i == j == 1
    # A quartic with four distinct roots requires all four odd valuations
    # in the residual quartic if their product is square.
    assert [row for row in product(range(5), repeat=4)
            if sum(row) <= 4 and all(x % 2 for x in row)] == [(1,1,1,1)]


if __name__ == '__main__':
    normal_block()
    branch_degrees()
    print('PASS: nodal normal-block determinant and splitting parity')
