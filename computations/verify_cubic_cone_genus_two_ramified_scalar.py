#!/usr/bin/env python3
"""Exact symmetric octic candidates for the ramified plane <u^2,1>.

2026-12-03 / v2.  r=1,tau=2,residual roots0/1.  This verifies necessary
presentation conditions, not the twenty-mark condition or an AS algebra.
The node parameter is sqrt(2)/2 (its conjugate follows by conjugation),
and the cusp parameter is1/4.  The default centre is (1,2,3,5,7).
The optional c03 centre reproduces the ten-component rank8 observation.
Requires SymPy and python-flint; no scratch files or caches are inputs.
"""
from __future__ import annotations
import argparse,json,math
from itertools import combinations_with_replacement,permutations
from pathlib import Path
import sympy as s
import flint
import cubic_cone_genus_two_coefficients as c
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from verify_cubic_cone_genus_two_moving_jet_duality import linear_operator,ordinary_operator,symmetrizer

LAM=s.symbols('lambda');Z=s.symbols('z')
PAIRS=list(combinations_with_replacement(range(4),2))
CENTRES={'general':(1,2,3,5,7),'c03':(1,0,0,1,0)}


def input_chart(kind,parameter=LAM):
    l=s.sympify(parameter);t,U,V=c.t,c.U,c.V
    if kind=='node':
        free=s.symbols('h b0 b2 d0 d2');h,b0,b2,d0,d2=free
        b=b0-((1+l)*b0+b2)*t+b2*t*t+l*b0*t**3
        d=d0-((s.Rational(1,2)+4*l)*d0+2*d2)*t+d2*t*t+l*d0*t**3
        e,target=1,3;columns=[0,3,5,7,9]
        keys=[(0,1),(1,0),(1,2),(2,1),(2,3)]
    else:
        free=s.symbols('h b0 b3 d0 d3');h,b0,b3,d0,d3=free
        b=b0+l*b0*t-((1+l)*b0+b3)*t*t+b3*t**3
        d=d0+l*d0*t-((1+2*l)*d0/4+2*d3)*t*t+d3*t**3
        e,target=2,1;columns=[0,3,4,7,8]
        keys=[(0,1),(1,0),(1,3),(2,2),(2,5)]
    A=(2-t)*h-(t-1)*b.subs(t,2)
    f=s.expand(A*U*U+b*U*V+t**e*d*V*V)
    tests=[b.coeff(t,target)-l*b0,d.coeff(t,target)-l*d0,
           b.subs(t,1),d.subs(t,2),A.subs(t,2)+b.subs(t,2)]
    assert all(s.expand(q)==0 for q in tests)
    g=[s.expand(s.diff(f,q)) for q in free]
    W=s.Matrix([[s.Poly(p,t,U,V).coeff_monomial(t**k*U**(2-j)*V**j)
                 for j,k in c.INPUT_KEYS] for p in g])
    assert W[:,[c.INPUT_KEYS.index(q) for q in keys]].det()==-1
    original=s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    bb=sum(original[2+i]*t**i for i in range(4));dd=sum(original[6+i]*t**i for i in range(4))
    conditions=[original[2+target]-l*original[2],original[6+target]-l*original[6],
                dd.subs(t,2),original[0]+2*original[1]+bb.subs(t,2),bb.subs(t,1)]
    constraints=s.Matrix([[s.diff(q,x) for x in original] for q in conditions])
    minor=s.factor(constraints[:,columns].det())
    assert minor==(-2 if kind=='node' else -4)
    coefficients=s.Matrix([[s.Poly(A,t).nth(i) for i in range(2)]
        +[s.Poly(b,t).nth(i) for i in range(4)]+[s.Poly(d,t).nth(i) for i in range(4)]]).jacobian(free)
    assert (constraints*coefficients).applyfunc(s.expand).is_zero_matrix
    sections=[{key:v for key,v in zip(c.INPUT_KEYS,W.row(i)) if v} for i in range(5)]
    kappa=[{(0,0):-1,(0,1):1},({(1,0):1,(1,3):1} if kind=='node' else {(1,0):1}),
           {(1,e):1},{(1,e+1):1}]
    return sections,kappa,{'constraint_minor':minor,'constraint_columns':columns,
                           'H5_frame_minor':-1,'H5_free_coefficient_keys':keys}


def ordinary_frame(kind,centre):
    sections,kappa,h5=input_chart(kind)
    linear=linear_operator(sections,kappa)
    frame=polynomial_kernel(linear,(LAM,))
    assert frame.shape==(4,20)
    matrix=s.Matrix(4,4,lambda i,j:sum(centre[k]*frame[j,5*i+k] for k in range(5)))
    determinant=s.factor(matrix.det(method='domain-ge'));assert determinant!=0
    pivot=next(i for i,value in enumerate(centre) if value)
    inputs=[]
    for j in range(5):
        if j==pivot:continue
        keys=sections[j].keys()|sections[pivot].keys()
        inputs.append({key:s.expand(sections[j].get(key,0)-s.Rational(centre[j],centre[pivot])
                        *sections[pivot].get(key,0)) for key in keys})
    ordinary=ordinary_operator(inputs,kappa);certificate={}
    relations=polynomial_kernel(ordinary,(LAM,),certificate=certificate)
    assert relations.shape==(4,40) and certificate['rank']==36
    return h5,determinant,ordinary,relations,certificate,inputs,kappa


def generic_obstruction(kind):
    _,determinant,_,relations,_,_,_=ordinary_frame(kind,CENTRES['c03'])
    certificate={}
    kernel=polynomial_kernel(symmetrizer(relations),(LAM,),certificate=certificate)
    assert kernel.shape==(0,16) and certificate['rank']==16
    expected=(LAM**4*(LAM-1)**10*(2*LAM-1)**2*(2*LAM**2-1) if kind=='node'
              else LAM**31*(4*LAM-1))
    quotient=s.cancel(certificate['determinant']/expected)
    assert quotient!=0 and not quotient.free_symbols
    return {'kind':kind,'centre':CENTRES['c03'],'centre_determinant':str(determinant),
            'symmetrizer_rank':16,'minor_rows':certificate['rows'],
            'minor_columns':certificate['columns'],
            'minor_factorization':str(s.factor(certificate['determinant']))}


def coefficients(value,K):
    values=value.to_list() if K.is_AlgebraicField else [value]
    # In the quadratic case the stored order is constant,sqrt(2).
    return [s.Rational(v) for v in reversed(values)]+[s.Rational(0)]*((2 if K.is_AlgebraicField else 1)-len(values))


def integral_matrix(matrix,K,primitive=False):
    values=[K.from_sympy(q) for q in matrix]
    rational=[q for value in values for q in coefficients(value,K)]
    denominator=math.lcm(*(int(q.q) for q in rational))
    content=math.gcd(*(int(q*denominator) for q in rational)) if primitive else 1
    scale=s.Rational(denominator,content)
    answer=matrix.applyfunc(lambda q:K.to_sympy(K.from_sympy(q)*K.from_sympy(scale)))
    assert all(q.q==1 for value in answer for q in coefficients(K.from_sympy(value),K))
    return answer,scale


def encoded(value,K):
    return [str(q) for q in coefficients(K.from_sympy(value),K)]


def input_image_dimension(inputs,parameter,K):
    """An exact rank-two Jacobian on the affine input surface."""
    t,u=s.symbols('t u')
    polynomials=[s.expand(sum(value.subs(LAM,parameter)*t**k*u**(2-j)
                             for (j,k),value in row.items())) for row in inputs]
    point={t:3,u:1}
    values=[K.from_sympy(q.subs(point)) for q in polynomials]
    assert values[0]
    derivatives=[[K.from_sympy(s.diff(q,v).subs(point)) for v in (t,u)]
                 for q in polynomials]
    jacobian=[[(derivatives[i][j]*values[0]-values[i]*derivatives[0][j])
               /values[0]**2 for j in range(2)] for i in (1,2)]
    determinant=jacobian[0][0]*jacobian[1][1]-jacobian[0][1]*jacobian[1][0]
    assert determinant
    return {'source_point_t_u':[3,1],'denominator_coordinate_index':0,
            'ratio_coordinate_indices':[1,2],
            'denominator_value':encoded(K.to_sympy(values[0]),K),
            'jacobian_determinant':encoded(K.to_sympy(determinant),K),
            'input_image_dimension':2}


def absolute_octic(kind,R,inputs,parameter,denominator):
    K=s.QQ.algebraic_field(s.sqrt(2)) if kind=='node' else s.QQ
    p,root=(17,6) if kind=='node' else (41,0)
    assert int(denominator)%p!=0
    def reduce(value):
        cs=coefficients(K.from_sympy(value),K)
        assert all(q.q%p!=0 for q in cs)
        return sum(int(q.p)%p*pow(int(q.q)%p,-1,p)*pow(root,i,p)
                   for i,q in enumerate(cs))%p
    ctx=flint.fmpz_mod_mpoly_ctx.get(('x0','x1','x2','x3'),p,'lex');X=ctx.gens()
    N=[[sum((reduce(R[j,10*i+n])*X[u]*X[v] for n,(u,v) in enumerate(PAIRS)),ctx.constant(0))
         for j in range(4)] for i in range(4)]
    f=ctx.constant(0)
    for perm in permutations(range(4)):
        inversions=sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        term=ctx.constant(-1 if inversions%2 else 1)
        for i in range(4):term*=N[i][perm[i]]
        f+=term
    assert not f.is_zero() and f.total_degree()==8
    assert all(sum(m)==8 for m in f.to_dict())
    content,factors=f.factor()
    assert len(factors)==1 and factors[0][0].total_degree()==8 and factors[0][1]==1
    assert ctx.constant(int(content))*factors[0][0]==f
    t,u=3,1
    point=[sum(reduce(value.subs(LAM,parameter))*pow(t,k,p)*pow(u,2-j,p)
               for (j,k),value in row.items())%p for row in inputs]
    assert any(point) and int(f(*point))%p==0
    gradient=[int(f.derivative(i)(*point))%p for i in range(4)]
    assert any(gradient)
    return {'prime':p,'sqrt2_image':root if kind=='node' else None,
            'integral_relation_scale':str(denominator),'scale_is_unit':True,
            'homogeneous_degree':8,'nonzero_reduction':True,
            'factor_degrees_and_exponents':[[8,1]],'factor_content':int(content),
            'source_point_t_u':[t,u],'smooth_point':point,'gradient':gradient,
            'reduced_determinant_terms':[[list(m),int(v)] for m,v in f.to_dict().items()],
            'conclusion':'Absolutely irreducible degree8, over the residue algebraic closure and in characteristic zero; the integral homogeneous model is primitive at the specified prime.'}


def candidate(kind,centre_name='general'):
    centre=CENTRES[centre_name]
    h5,linear_det,O,R,oc,inputs,kappa=ordinary_frame(kind,centre)
    parameter=s.sqrt(2)/2 if kind=='node' else s.Rational(1,4)
    K=s.QQ.algebraic_field(s.sqrt(2)) if kind=='node' else s.QQ
    normal=lambda q:K.to_sympy(K.from_sympy(q.subs(LAM,parameter)))
    assert K.from_sympy(oc['determinant'].subs(LAM,parameter))
    centre_det=normal(linear_det);assert K.from_sympy(centre_det)
    O=O.applyfunc(normal);R=R.applyfunc(normal)
    R,relation_denominator=integral_matrix(R,K)
    assert (O.to_DM().convert_to(K)*R.T.to_DM().convert_to(K)).is_zero_matrix
    sigma=symmetrizer(R);sc={}
    dual=polynomial_kernel(sigma,(Z,),coefficient_field=K,certificate=sc)
    assert dual.shape==(1,16) and sc['rank']==15
    T=s.Matrix(4,4,list(dual));T,_=integral_matrix(T,K,primitive=True)
    assert (sigma.to_DM().convert_to(K)*s.Matrix(list(T)).to_DM().convert_to(K)).is_zero_matrix
    determinant_T=T.to_DM().convert_to(K).det();assert determinant_T
    upper=s.Matrix([[K.to_sympy(sum((K.from_sympy(T[i,v])*K.from_sympy(R[j,10*v+n])
                     for v in range(4)),K.zero)) for n in range(10)] for i,j in PAIRS])
    uc={};upper_kernel=polynomial_kernel(upper,(Z,),coefficient_field=K,certificate=uc)
    expected_rank=10 if centre_name=='general' else 8
    assert uc['rank']==expected_rank and upper_kernel.rows==10-expected_rank
    data={'kind':kind,'parameter':str(parameter),'coefficient_basis':['1','sqrt(2)'] if kind=='node' else ['1'],
          'geometry':'r=1,tau=2,roots0/1,Lambda=<u^2,1>','centre':centre,'H5':h5,
          'linear_centre_determinant':encoded(centre_det,K),
          'ordinary_rank':36,'ordinary_minor_rows':oc['rows'],'ordinary_minor_columns':oc['columns'],
          'ordinary_minor_at_parameter':encoded(normal(oc['determinant']),K),
          'relation_rows_sparse':[[[j,encoded(value,K)] for j,value in enumerate(R.row(i)) if value]
                                  for i in range(4)],
          'symmetrizer':[[encoded(T[i,j],K) for j in range(4)] for i in range(4)],
          'symmetrizer_kernel_dimension':1,'symmetrizer_determinant':encoded(K.to_sympy(determinant_T),K),
          'symmetry_minor_rows':sc['rows'],'symmetry_minor_columns':sc['columns'],
          'ten_component_rank':expected_rank,'ten_component_minor_rows':uc['rows'],
          'ten_component_minor_columns':uc['columns'],
          'all_original_coefficient_identities':'PASS',
          'status':'Necessary symmetric-presentation conditions only; the twenty-mark and AS conditions are not asserted.'}
    if centre_name=='general':
        data['input_image_dimension_certificate']=input_image_dimension(inputs,parameter,K)
        data['absolute_octic']=absolute_octic(kind,R,inputs,parameter,relation_denominator)
    print(kind,centre_name,'symdim1, detT nonzero, ten-component rank',expected_rank,flush=True)
    return data


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--centre',choices=list(CENTRES),default='general');parser.add_argument('--json',type=Path)
    args=parser.parse_args();kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    generic=[generic_obstruction(kind) for kind in kinds]
    results=[candidate(kind,args.centre) for kind in kinds]
    data={'version':2,'date':'2026-12-03','scope':'Ramified scalar symmetric octic presentations; no actual-window or AS existence claim',
          'generic_obstructions':generic,'results':results}
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(data,default=str,indent=2)+'\n')
    print('PASS',flush=True)


if __name__=='__main__':main()
