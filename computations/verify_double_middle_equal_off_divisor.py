"""Uniform tangent upper bound69 off the equal-ratio extreme-weight divisor.

A rational witness chooses rows and columns only.  Every chosen minor is then
computed exactly in Q(a,q,r); simple zero divisors give a rank loss of at most
one by the determinant differential.  No generic-rank extrapolation is used.
"""
import json
import sympy as sp
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_torus_all_tangents import schur_blocks, rank_chart, unit_part_removed, ROWS, COLS


def sparse_pivot_determinant(matrix):
    matrix = matrix.copy()
    factor = sp.Integer(1)
    while matrix.rows > 5:
        nr = [sum(matrix[i,j] != 0 for j in range(matrix.cols)) for i in range(matrix.rows)]
        nc = [sum(matrix[i,j] != 0 for i in range(matrix.rows)) for j in range(matrix.cols)]
        choices = [(int(bool(matrix[i,j].free_symbols)),(nr[i]-1)*(nc[j]-1),
                    sp.count_ops(matrix[i,j]),i,j)
                   for i in range(matrix.rows) for j in range(matrix.cols) if matrix[i,j]]
        _,_,_,i,j = min(choices)
        pivot = matrix[i,j]
        factor = sp.cancel(factor*(-1)**(i+j)*pivot)
        rows = [k for k in range(matrix.rows) if k != i]
        cols = [k for k in range(matrix.cols) if k != j]
        matrix = sp.Matrix([[sp.cancel(matrix[x,y]-matrix[x,j]*matrix[i,y]/pivot)
                             if matrix[x,j] and matrix[i,y] else matrix[x,y]
                             for y in cols] for x in rows])
    return sp.factor(factor*matrix.det(method='domain-ge'))


def verify():
    a,q,r = sp.symbols('a q r')
    delta = 1-q*r
    G = a+1+a*r*r+q*q
    H = -a*q*r+a*r*r+2*a+q*q+3*q*r-2
    assert sp.expand(q*sp.diff(H,q)+r*sp.diff(H,r)-2*H+4*(a-1)) == 0
    tensor = double_middle_display('diagonal',a,a,sp.Matrix([[1,q],[r,1]]))
    blocks,pivots = schur_blocks(tensor,(0,1,1,2),(a,q,r),(a,a-1,delta),ROWS,COLS)
    minor_sizes = [1,8,23,40,47,40,23,8,1]
    residual_factors = [1,1,q,H,q,1,r,1,1]
    tangent_upper = []
    certificates = []
    for degree,M in blocks.items():
        rows,cols = rank_chart(M.subs({a:2,q:2,r:3}))
        assert len(cols) == minor_sizes[degree]
        determinant = sparse_pivot_determinant(M.extract(rows,cols))
        remaining = unit_part_removed(determinant,(a,q,r),(a,a-1,delta,G))
        assert sp.Poly(remaining,a,q,r).monic() == sp.Poly(residual_factors[degree],a,q,r).monic()
        loss = int(residual_factors[degree] != 1)
        upper = M.cols-len(cols)+loss
        tangent_upper.append(upper)
        certificates.append({'weight':degree,'rows':rows,'columns':cols,
                             'minor':str(determinant),'possible_simple_zero':str(residual_factors[degree]),
                             'kernel_upper':upper})
        print(json.dumps({'weight':degree,'kernel_upper':upper,'result':'PASS'}),flush=True)
    assert tangent_upper == [0,0,6,17,24,16,6,0,0]
    assert sum(tangent_upper) == 69
    return {'coefficient_ring':'Q[a,q,r,1/(a*(a-1)*(1-q*r)*G)]',
            'cut_pivots':pivots,'all_schur_rows':200,'all_variables':256,
            'certificates':certificates,'uniform_tangent_upper_bound':69,
            'differential_identity':'q*H_q+r*H_r=2*H-4*(a-1)',
            'limits':'No exact tangent claim or full-fiber membership on G=0.',
            'result':'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
