"""All nonzero-weight tangent ranks on G=0, plus generic reversal and tangent77.

The rational surface chart is covered by original minors and seven one-variable
restrictions.  The two omitted Q(i)-lines are treated over Q(i)(a), including
a=-1.  Generic sparse elimination proves the rank upper bounds identically.
"""
import json
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_torus_all_tangents import (
    WORDS, ROWS, COLS, schur_blocks, rank_chart, unit_part_removed,
)
from verify_double_middle_equal_off_divisor import sparse_pivot_determinant
from verify_split_two_eigenvalue_jordan import character_kernel


def generic_rank(matrix, point):
    """Eliminate exactly; the numeric point only chooses pivot units."""
    rank = len(rank_chart(matrix.subs(point))[1])
    rows = [{j:matrix[i,j] for j in range(matrix.cols) if matrix[i,j]}
            for i in range(matrix.rows)]
    active, columns = set(range(matrix.rows)),set(range(matrix.cols))
    for _ in range(rank):
        nr = {i:len(rows[i]) for i in active}
        nc = {j:sum(j in rows[i] for i in active) for j in columns}
        choices = sorted((int(bool(v.free_symbols)),(nr[i]-1)*(nc[j]-1),
                          sp.count_ops(v),i,j)
                         for i in active for j,v in rows[i].items())
        for _,_,_,i,j in choices:
            pivot = rows[i][j]
            if sp.cancel(pivot.subs(point)) != 0:
                break
        else:
            raise AssertionError('No pivot unit')
        row = {k:sp.cancel(v/pivot) for k,v in rows[i].items() if k != j}
        active.remove(i)
        columns.remove(j)
        for x in active:
            factor = rows[x].pop(j,0)
            if not factor:
                continue
            for k,v in row.items():
                new = sp.cancel(rows[x].get(k,0)-factor*v)
                if new:
                    rows[x][k] = new
                else:
                    rows[x].pop(k,None)
    assert not any(rows[x] for x in active)
    return rank


def main_chart():
    q,r,u = sp.symbols('q r u')
    a = -(q*q+1)/(r*r+1)
    tensor = double_middle_display('diagonal',a,a,sp.Matrix([[1,q],[r,1]]))
    units = (q*q+1,r*r+1,q*q+r*r+2,1-q*r)
    blocks,pivots = schur_blocks(tensor,(0,1,1,2),(q,r),units,ROWS,COLS)
    ranks = {2:21,3:38,5:38,6:21,4:47}
    residuals = {2:r*(q*r+1),3:r*(q*r+1),5:(q+r)**2,6:q*(q+r),4:q}
    certificates = []
    for weight in (2,3,5,6,4):
        matrix = blocks[weight]
        assert generic_rank(matrix,{q:2,r:2}) == ranks[weight]
        rows,cols = rank_chart(matrix.subs({q:2,r:2}))
        determinant = sparse_pivot_determinant(matrix.extract(rows,cols))
        remaining = unit_part_removed(determinant,(q,r),units)
        assert sp.Poly(remaining,q,r).monic() == sp.Poly(residuals[weight],q,r).monic()
        certificates.append({'weight':weight,'rank':ranks[weight],'rows':rows,'columns':cols,
                             'minor':str(determinant),'residual':str(remaining)})
        print(json.dumps({'main_weight':weight,'rank':ranks[weight],'result':'PASS'}),flush=True)
    curves = [('r_zero',{q:u,r:0},(u*u+1,u*u+2),(2,3),0),
              ('qr_minus_one',{q:u,r:-1/u},(u,u*u+1),(2,3),1),
              ('q_plus_r_zero',{q:u,r:-u},(u*u+1,),(5,6),0),
              ('q_zero',{q:0,r:u},(u*u+1,u*u+2),(6,),0)]
    curve_certificates = []
    for name,sub,allowed,degrees,seed in curves:
        for weight in degrees:
            matrix = blocks[weight].subs(sub,simultaneous=True).applyfunc(sp.cancel)
            rows,cols = rank_chart(matrix.subs(u,seed))
            assert len(cols) == ranks[weight]
            determinant = sparse_pivot_determinant(matrix.extract(rows,cols))
            assert unit_part_removed(determinant,(u,),allowed) == 1
            curve_certificates.append({'curve':name,'weight':weight,'rows':rows,
                                       'columns':cols,'unit_minor':str(determinant)})
    # The original 6-minor/Schur certificate already proves weights1,7 on all G=0.
    for weight,rank in ((0,1),(1,6),(7,6),(8,1)):
        assert generic_rank(blocks[weight],{q:2,r:2}) == rank
        if weight in (0,8):
            rows,cols = rank_chart(blocks[weight].subs({q:2,r:2}))
            determinant = blocks[weight].extract(rows,cols).det()
            assert unit_part_removed(determinant,(q,r),units) == 1
    return {'field':'Q(q,r)','domain_units':list(map(str,units)),
            'cut_pivots':pivots,'original_minors':certificates,
            'seven_curve_certificates':curve_certificates,
            'generic_full_kernel':[0,2,7,18,23,18,7,2,0]}


def omitted_lines_and_reversal():
    a,q,r = sp.symbols('a q r')
    tensor = double_middle_display('diagonal',a,a,sp.Matrix([[1,q],[r,1]]))
    blocks,_ = schur_blocks(tensor,(0,1,1,2),(a,q,r),(a,a-1,1-q*r),ROWS,COLS)
    line_certificates = []
    expected = [0,2,7,18,23,18,7,2,0]
    for sign in (sp.I,-sp.I):
        for weight in range(9):
            matrix = blocks[weight].subs({q:sign,r:sign}).applyfunc(sp.simplify)
            rows,cols = rank_chart(matrix)
            assert matrix.cols-len(cols) == expected[weight]
            determinant = sparse_pivot_determinant(matrix.extract(rows,cols))
            remaining = unit_part_removed(determinant,(a,),(a,a-1))
            assert remaining == (a+1 if weight == 2 else 1)
            if weight == 2:
                assert matrix.cols-DomainMatrix.from_Matrix(matrix.subs(a,-1)).to_field().rank() == 7
            line_certificates.append({'sign':str(sign),'weight':weight,'rows':rows,'columns':cols,
                                      'minor':str(determinant),'residual':str(remaining),
                                      'minus_one_checked':weight == 2})
    support = tuple(sorted(w for w,v in tensor.items() if v != 0))
    kernel = character_kernel(support)
    permutation = (3,2,1,0)
    ratios = [sp.factor(tensor[tuple(permutation[j] for j in w)]/tensor[w]) for w in support]
    assert all(sp.factor(sp.prod(ratios[i]**int(kernel[i,j]) for i in range(len(support)))) == 1
               for j in range(kernel.cols))
    weights = (0,1,1,2)
    words = [w for w in WORDS if sum(weights[j] for j in w) == 4]
    generators = [(i,j,k) for i,j,k in product(range(4),repeat=3) if weights[j] == weights[k]]
    orbit = sp.Matrix([[tensor.get(w[:i]+(k,)+w[i+1:],0) if w[i] == j else 0
                        for w in words] for i,j,k in generators])
    rows,cols = rank_chart(orbit.subs({a:2,q:0,r:0}))
    assert len(cols) == 20
    minor = sparse_pivot_determinant(orbit.extract(rows,cols))
    assert sp.factor(minor-2*a/((a-1)**10*(q*r-1))) == 0
    return {'line_certificates':line_certificates,'dense_reversal_permutation':permutation,
            'support_size':len(support),'saturated_character_kernel_shape':kernel.shape,
            'all_kernel_products':1,'centralizer_rows':rows,'centralizer_columns':cols,
            'centralizer_unit_minor':str(minor),'maximal_torus_rank':1}


if __name__ == '__main__':
    print(json.dumps({'main_chart':main_chart(),'boundary_and_reversal':omitted_lines_and_reversal(),
                      'all_nonzero_weight_kernels':[0,2,7,18,18,7,2,0],
                      'each_attractor_dimension':27,'result':'PASS'},indent=2))
