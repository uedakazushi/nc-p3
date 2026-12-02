"""Reconstruct the ramified scalar self-dual pair in the old generators.

2026-12-03 / v2.  This is a small coefficient constructor for subsequent
centre calculations.  It regenerates its input, uses no scratch pickle,
and checks symmetry, L(c03)=I, N(c03)=0, detN!=0 and L*N=N*L.T exactly.
The general-centre certificate identifies the generated module with its
quadratic cokernel.  Monic elimination and its Hilbert series then prove
exactness of this presentation; no actual-window hypothesis is used.
"""
from __future__ import annotations
import sympy as s
from itertools import combinations_with_replacement
import verify_cubic_cone_genus_two_ramified_scalar as source
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from verify_cubic_cone_genus_two_moving_jet_duality import linear_operator


def presentation(kind='cusp'):
    data=source.candidate(kind,'c03')
    K=s.QQ.algebraic_field(s.sqrt(2)) if kind=='node' else s.QQ
    parameter=s.sqrt(2)/2 if kind=='node' else s.Rational(1,4)
    Y=s.symbols('Y0:5');X=s.symbols('x0:4')
    pairs=list(combinations_with_replacement(range(4),2))
    def decode(values):
        return K.from_sympy(sum(s.Rational(q)*s.sqrt(2)**i for i,q in enumerate(values)))
    R=[[K.zero]*40 for _ in range(4)]
    for i,row in enumerate(data['relation_rows_sparse']):
        for j,value in row:R[i][j]=decode(value)
    T=s.Matrix([[K.to_sympy(decode(value)) for value in row] for row in data['symmetrizer']])
    inverse=T.T.to_DM().convert_to(K).inv().to_Matrix()
    coeff=[]
    for i in range(4):
        for j in range(4):
            for n in range(10):
                coeff.append(sum((R[v][10*i+n]*K.from_sympy(inverse[v,j]) for v in range(4)),K.zero))
    first=next(q for q in coeff if q)
    vector=s.Matrix([K.to_sympy(q/first) for q in coeff])
    vector,_=source.integral_matrix(vector,K,primitive=True)
    N=s.Matrix(4,4,lambda i,j:sum(vector[40*i+10*j+n]*X[u]*X[v]
                                for n,(u,v) in enumerate(pairs)))
    assert N==N.T
    centre=tuple(data['centre']);pivot=next(i for i,q in enumerate(centre) if q)
    old_inputs=[Y[j]-s.Rational(centre[j],centre[pivot])*Y[pivot] for j in range(5) if j!=pivot]
    N=N.subs(dict(zip(X,old_inputs)),simultaneous=True).applyfunc(s.expand)

    sections,kappa,_=source.input_chart(kind)
    linear=linear_operator(sections,kappa)
    frame=polynomial_kernel(linear,(source.LAM,))
    assert frame.shape==(4,20)
    frame=frame.applyfunc(lambda q:K.to_sympy(K.from_sympy(q.subs(source.LAM,parameter))))
    raw=s.Matrix(4,4,lambda i,j:sum(frame[j,5*i+k]*Y[k] for k in range(5)))
    C=raw.subs(dict(zip(Y,centre)))
    inverse=C.to_DM().convert_to(K).inv().to_Matrix()
    L=(raw*inverse).applyfunc(s.expand)
    domain=K.poly_ring(*Y)
    left=L.to_DM().convert_to(domain);right=N.to_DM().convert_to(domain)
    assert (left*right-right*left.transpose()).is_zero_matrix
    assert L.subs(dict(zip(Y,centre))).applyfunc(s.simplify)==s.eye(4)
    assert N.subs(dict(zip(Y,centre))).is_zero_matrix
    determinant_point=(0,1,2,3,4)
    determinant=N.subs(dict(zip(Y,determinant_point))).to_DM().convert_to(K).det()
    assert determinant
    return {'L':L,'N':N,'variables':Y,'field':K,'parameter':parameter,'old_centre':centre,
            'determinant_point':determinant_point,'determinant_value':K.to_sympy(determinant)}
