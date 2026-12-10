"""All-parameter extreme-weight tangents and a three-chart cover of beta=1."""
import json
import sympy as sp
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_torus_all_tangents import schur_blocks, ROWS, COLS


def verify():
    p,q,r,t,h,u = sp.symbols('p q r t h u')
    C = sp.Matrix([[p,q],[r,t]])
    delta = p*t-q*r
    exceptional = 2*p*t-q*q+q*t-r*r-r*t
    tensor = double_middle_display('tangent',1,1,C)
    blocks, pivots = schur_blocks(tensor,(0,1,1,2),(p,q,r,t),(delta,),ROWS,COLS)
    assert pivots == ['1','1']
    N = sp.Matrix([[p*t-r*r-r*t,p*q-p*r-q*r],[-t*(q-r-t),p*t-q*q+q*t]])/delta
    assert sp.factor(N.det()) == 1
    certificates = []
    for degree,rows,cols in [(1,[4,5,6,7,0,1],[0,1,4,5,2,3]),
                             (7,[0,1,2,3,4,5],[2,3,6,7,4,5])]:
        M = blocks[degree]
        assert M.shape == (8,8)
        pivot = M.extract(rows,cols)
        assert sp.factor(pivot.det()) == delta**2
        other_rows = [j for j in range(8) if j not in rows]
        other_cols = [j for j in range(8) if j not in cols]
        residual = M.extract(other_rows,other_cols)-M.extract(other_rows,cols)*pivot.inv()*M.extract(rows,other_cols)
        assert (residual-exceptional*N).applyfunc(sp.factor) == sp.zeros(2)
        certificates.append({'weight':degree,'unit_six_rows':rows,'unit_six_columns':cols,
                             'unit_minor':'(p*t-q*r)^2','remaining_block':'F*N, det(N)=1'})
    shear = sp.Matrix([[1,u],[0,1]])
    transformed = h*shear*C*shear.T
    # The two mixed forms at adjacent positions are unchanged by opposite shears.
    a,b = sp.symbols('a b')
    form = sp.Matrix([[a,b],[b,0]])
    assert (shear*form*shear.inv().T-form).applyfunc(sp.expand) == sp.zeros(2)
    first = transformed.subs({h:1/t,u:-(q+r)/(2*t)}).applyfunc(sp.factor)
    z = (q-r)/(2*t)
    v = (p*t-(q+r)**2/4)/t**2
    assert (first-sp.Matrix([[v,z],[-z,1]])).applyfunc(sp.factor) == sp.zeros(2)
    assert sp.factor(exceptional/t**2-2*(v-z*z+z)) == 0
    assert sp.factor(delta/t**2-(v+z*z)) == 0
    second = transformed.subs(t,0).subs({u:-p/(q+r),h:1/r}).applyfunc(sp.factor)
    assert second == sp.Matrix([[0,q/r],[1,0]])
    third = transformed.subs({q:-r,t:0,h:1/r}).applyfunc(sp.factor)
    assert third == sp.Matrix([[p/r,-1],[1,0]])
    return {'field':'Q[p,q,r,t,1/(p*t-q*r)]',
            'full_cut_pivot_determinants':pivots,'extreme_weight_certificates':certificates,
            'kernels_off_F':[0,0],'kernels_on_F':[2,2],
            'three_chart_cover_verified':True,
            'limits':'Other tangent weights, finite flowing-fiber membership and indexed isomorphisms not asserted.',
            'result':'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
