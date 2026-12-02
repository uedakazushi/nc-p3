#!/usr/bin/env python3
"""Exact nonempty-open exclusion for the two moving-jet scalar surfaces.

2026-12-03 / v1. The parameters are lambda and a, a!=0, with r=1,
tau=2, residual roots0/1 and Lambda=<u^2+a,u>. All kernels are computed
over QQ(lambda,a), checked against the entire polynomial operator and
certified by a specified original maximal minor. The minor for the
projected quadratic map is specified by row/column indices and its exact
nonzero residue at(lambda,a)=(2,2); no multivariate gcd is used to assert
an empty common zero set. This proves an explicitly defined dense open,
not every moving-jet parameter or the full AS classification.
"""
from __future__ import annotations

import argparse,json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_coefficients as c
import cubic_cone_genus_two_moving_jet as chart
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
import verify_cubic_cone_genus_two_joint_polar_scalar as scalar
import verify_cubic_cone_genus_two_joint_polar_special as special

L,A=chart.LAM,chart.JET
POINT={L:s.Integer(2),A:s.Integer(2)}


def multiply(left,right):
    u,v=left.to_DM(),right.to_DM()
    u,v=u.unify(v)
    return (u*v).to_Matrix()


def primitive(values):
    return scalar.polynomial_primitive(values)


def verify(kind):
    reports=[]
    def kernel(matrix,name,rank):
        certificate={}
        result=polynomial_kernel(matrix,(L,A),verbose=True,
            name=kind+':'+name,certificate=certificate)
        assert certificate['rank']==rank,(name,certificate['rank'],rank)
        determinant=s.factor(certificate['determinant'])
        assert determinant.subs(POINT)!=0,(name,'chosen minor vanishes at base point')
        reports.append(dict(matrix=name,shape=list(matrix.shape),rank=rank,
            rows=certificate['rows'],columns=certificate['columns'],
            determinant=str(determinant),
            free_coordinates_divide_minor=True))
        return result

    g,W,sections,kappa,E=chart.input_chart(kind,0)
    B,Q=special.operators(sections,kappa)
    basic=json.loads(scalar.DATA.read_text())['data'][kind]
    linear=s.Matrix(scalar.decode(basic['linear_basis'],20))
    # In kappa_i tensor g_j coordinates, only(i,j)=(0,3),(0,4)
    # have weight0; the other eighteen coordinates have weight1 in a.
    weights=s.diag(*[1 if i in(3,4) else A for i in range(20)])
    linear=linear*weights
    linear=s.Matrix([primitive(linear.row(i)) for i in range(4)])
    scalar.zero_product(B,linear.T)
    kernel(linear.T,'linear-frame',4)
    assert kernel(B,'linear-operator',16).rows==4
    products=[scalar.symmetric_product(list(linear.row(i)),
        list(linear.row(j)),i==j) for i,j in combinations_with_replacement(range(4),2)]
    K=kernel(Q,'quadratic-operator',132)
    assert K.shape==(18,150)
    joined=s.Matrix(products).T.row_join(K.T)
    pivots=joined.to_DM().rref()[1]
    assert len(pivots)==18 and list(pivots[:10])==list(range(10))
    decomposition=joined[:,list(pivots)].T
    scalar.zero_product(Q,decomposition.T)
    kernel(decomposition.T,'quadratic-frame',18)
    residual=decomposition[10:,:]

    D=s.zeros(50,16)
    for i,(u,v) in enumerate(c.PAIRS):
        for j in range(5):
            for r in range(4):
                for z in range(4):
                    D[5*i+j,4*r+z]=((linear[z,5*v+j] if u==r else 0)
                                       +(linear[z,5*u+j] if v==r else 0))
    T=kernel(D.T,'derivative-transpose',16)
    assert T.shape==(34,50)
    product_hessians=s.Matrix.hstack(*(special.hessian(q) for q in products))
    scalar.zero_product(T,product_hessians)
    R=s.Matrix.hstack(*(special.hessian(list(residual.row(i))) for i in range(8)))
    Z=multiply(T,R)
    d=10 if kind=='node' else 11
    F=kernel(Z,'polar-operator',40-d)
    assert F.shape==(d,40)
    ZE=multiply(Z,s.kronecker_product(s.eye(8),E.T))
    assert kernel(ZE,'E-supported-polar-operator',12).shape==(4,16)

    Bline=(s.Matrix([[1+8*L,2,4,0,0]]) if kind=='node'
           else s.Matrix([[1+2*L,4,8,0,0]]))
    delta=s.Rational(1,2)-3*L if kind=='node' else (3+2*L)/4
    Dline=s.Matrix([[0,0,0,delta,-1]])
    P=s.Matrix([[1,0,0],[-Bline[0]/Bline[1],-2,0],[0,1,0],
                [0,0,1],[0,0,delta]])
    assert E==(Bline+2*Dline).col_join(-Bline-Dline)
    scalar.zero_product(E,P)
    assert P.extract([0,2,3],[0,1,2])==s.eye(3)
    full=[]
    contents=[]
    for i in range(d):
        original=(s.Matrix(8,5,list(F.row(i)))*P).applyfunc(s.expand)
        q=s.Matrix(8,3,primitive(list(original)))
        if any(q):
            index=next(j for j,value in enumerate(q) if value)
            h=s.factor(s.cancel(original[index]/q[index]))
            assert (original-h*q).applyfunc(s.expand).is_zero_matrix
        else:
            h=s.Integer(1)
        full.append(q)
        contents.append(h)
    flattened=s.Matrix.hstack(*(q.reshape(24,1) for q in full))
    _,indices=c.modular_pivots(flattened.subs(POINT))
    assert len(indices)==d-4
    tensors=[full[i] for i in indices]
    selected_contents=[contents[i] for i in indices]
    assert all(h.subs(POINT)!=0 for h in selected_contents)
    quotient_frame=s.Matrix.hstack(*(q.reshape(24,1) for q in tensors))
    kernel(quotient_frame,'projected-frame',d-4)

    C=s.Matrix([[q[i,j] for q in tensors] for i in range(8) for j in range(2)])
    candidate=kernel(C,'one-column-candidate',d-5)
    assert candidate.rows==1
    coordinates=list(candidate.row(0))
    unique=sum((coefficient*q for coefficient,q in zip(coordinates,tensors)),
               s.zeros(8,3)).applyfunc(s.expand)
    assert unique[:,:2].is_zero_matrix
    b=s.Matrix(primitive(unique[:,2]))
    first=next(i for i in range(8) if b[i])
    h=s.factor(s.cancel(unique[first,2]/b[first]))
    assert (unique[:,2]-h*b).applyfunc(s.expand).is_zero_matrix
    assert h.subs(POINT)!=0

    # This polynomial identity puts the square of the nonzero tensor
    # b tensor(0,0,1) in the quadratic-minor kernel. The displayed minor
    # indices specify a literal polynomial of the full generic matrix,
    # without storing or expanding its large coefficients.
    Mpoint=scalar.minors_matrix([q.subs(POINT) for q in tensors])
    expected=Mpoint.cols-1
    rows,columns=c.modular_pivots(Mpoint)
    assert len(rows)==expected
    value=c.determinant_mod(Mpoint.extract(rows,columns))
    assert value
    minor=dict(matrix='projected-quadratic-minors',shape=list(Mpoint.shape),
        rank=expected,rows=rows,columns=columns,
        specialization={'lambda':2,'a':2},prime=c.PRIME,
        determinant_mod_prime=value,
        polynomial_definition='The indicated minor of minors_matrix(tensors), before specialization.')

    f=s.Matrix([[0,0,0,1,0]])
    assert f*P==s.Matrix([[0,0,1]])
    candidates=s.Matrix.hstack(*[(b*q).reshape(40,1) for q in(Bline,Dline,f)])
    Gamma=multiply(Z,candidates)
    assert kernel(Gamma,'linear-lift',3).shape==(0,3)
    print(kind,'PASS exact moving-jet scalar support on the specified dense open',flush=True)
    return dict(kind=kind,parameters=['lambda','a'],base_point={'lambda':2,'a':2},
        fixed_geometry=dict(r=1,tau=2,residual_roots=[0,1],jet_plane='<u^2+a,u>'),
        dimensions=dict(linear_kernel=4,quadratic_kernel=18,polar_kernel=d,
            E_supported_kernel=4,projected_kernel=d-4),
        exact_rank_certificates=reports,projected_quadratic_minor=minor,
        projected_tensor_indices=indices,
        projected_contents=[str(s.factor(q)) for q in selected_contents],
        candidate_content=str(h),unique_quotient_factor=[0,0,1],
        open_definition='a and every displayed determinant/content, including the literal projected-quadratic minor, are nonzero; node also requires lambda!=0.',
        conclusion='Every actual window in this nonempty dense open is excluded. The complement remains separate; this is not whole-surface exclusion.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=('node','cusp','all'),default='all')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    reports=[]
    for kind in(('node','cusp') if args.kind=='all' else(args.kind,)):
        reports.append(verify(kind))
        if args.json:
            args.json.write_text(json.dumps(dict(version=1,date='2026-12-03',
                scope='two-parameter minor-open exclusion, not all moving jets',
                results=reports),indent=2)+'\n')


if __name__=='__main__':
    main()
