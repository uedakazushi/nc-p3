"""All-parameter affine tangents65/77 on the positive-root double-middle family.

The proved three-chart cover reduces every possible nonunit minor to four
rational curves and exactly five rational points.  The two remaining boundary
displays are checked over Q(i).  No sampled-point inference is used.
"""
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_torus_all_tangents import schur_blocks, rank_chart, ROWS, COLS, unit_part_removed


def verify():
    p,q,r,t,u,z,k = sp.symbols('p q r t u z k')
    delta = p*t-q*r
    tensor = double_middle_display('tangent',1,1,sp.Matrix([[p,q],[r,t]]))
    blocks,pivots = schur_blocks(tensor,(0,1,1,2),(p,q,r,t),(delta,),ROWS,COLS)
    ordinary = [0,0,5,16,23,16,5,0,0]
    exceptional = [0,2,7,18,23,18,7,2,0]
    charts = [
        ('first',{p:k+z*z-z,q:z,r:-z,t:1},(k,z),
         (k,k+2*z*z-z,z,2*z-1,k+z*z-z,k+z*z),ordinary),
        ('second',{p:0,q:z,r:1,t:0},(z,),(z,z-1,z+1,z*z+1),ordinary),
        ('third',{p:u,q:-1,r:1,t:0},(u,),(u,u-1),ordinary),
        ('z_zero',{p:k,q:0,r:0,t:1},(k,),(k,),ordinary),
        ('z_half',{p:k-sp.Rational(1,4),q:sp.Rational(1,2),r:-sp.Rational(1,2),t:1},
         (k,),(k,4*k-1,4*k+1),ordinary),
        ('v_zero',{p:0,q:z,r:-z,t:1},(z,),(z,z-1,2*z-1),ordinary),
        ('center_zero',{p:-z,q:z,r:-z,t:1},(z,),(z,z-1,2*z-1),ordinary),
        ('F_zero',{p:z*z-z,q:z,r:-z,t:1},(z,),(z,2*z-1),exceptional)]
    certificates = []
    for name,sub,variables,units,expected in charts:
        minors = []
        for degree,M in blocks.items():
            matrix = M.subs(sub,simultaneous=True).applyfunc(sp.factor)
            rows,cols = rank_chart(matrix)
            assert matrix.cols-len(cols) == expected[degree]
            determinant = sp.factor(matrix.extract(rows,cols).det(method='domain-ge'))
            assert unit_part_removed(determinant,variables,units) == 1
            minors.append({'weight':degree,'rows':rows,'columns':cols,'minor':str(determinant)})
        certificates.append({'chart':name,'kernel_dimensions':expected,'minors':minors})
        print(json.dumps({'chart':name,'tangent':sum(expected),'result':'PASS'}),flush=True)
    points = [('third0',(0,-1,1,0),ordinary),('third1',(1,-1,1,0),ordinary),
              ('second1',(0,1,1,0),ordinary),
              ('halfplus',(0,sp.Rational(1,2),-sp.Rational(1,2),1),ordinary),
              ('halfminus',(-sp.Rational(1,2),sp.Rational(1,2),-sp.Rational(1,2),1),ordinary),
              ('second_i',(0,sp.I,1,0),exceptional),
              ('second_minus_i',(0,-sp.I,1,0),exceptional)]
    for name,values,expected in points:
        sub = dict(zip((p,q,r,t),values))
        dimensions = []
        for M in blocks.values():
            matrix = M.subs(sub,simultaneous=True).applyfunc(sp.simplify)
            dimensions.append(matrix.cols-DomainMatrix.from_Matrix(matrix).to_field().rank())
        assert dimensions == expected
        print(json.dumps({'exceptional_point':name,'tangent':sum(dimensions),'result':'PASS'}),flush=True)
    return {'field':'Q on rational charts; Q(i) for the two boundary displays',
            'cut_pivot_determinants':pivots,'full_schur_rows':200,'full_variables':256,
            'off_F_tangent':65,'on_F_tangent':77,'chart_certificates':certificates,
            'limits':'This excludes finite flowing windows off F. Membership of the full F=0 fibers is not proved here.',
            'result':'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
