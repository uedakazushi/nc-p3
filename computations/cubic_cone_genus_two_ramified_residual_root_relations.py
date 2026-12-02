"""Original-generator relations for moving residual-root scalar models.

2026-12-03 / v1. Full relation frames on m=2J+1!=0; their polynomial
columns remain valid on m=0. This module makes no all-centre/AS claim.
"""
from __future__ import annotations
from itertools import combinations_with_replacement
import sympy as s
from cubic_cone_genus_two_ramified_residual_roots import model,checked_kernel


def relations(kind,degree):
    data=model(kind,verify=False)
    p,J=data['parameter_symbol'],data['root_shift']
    inputs=data['inputs_J'];old=data['old_kernel'];variables=data['variables']
    powers=list(combinations_with_replacement(range(5),degree))
    monomials=set();polynomials=[]
    for kernel in old:
        for indices in powers:
            poly=s.Poly(s.expand(kernel*s.prod(inputs[j] for j in indices)),*data['source_variables'])
            polynomials.append(poly.as_dict());monomials.update(poly.monoms())
    monomials=sorted(monomials)
    operator=s.Matrix([[poly.get(m,0) for poly in polynomials] for m in monomials])
    denominator=s.lcm([s.denom(q) for q in operator])
    for factor,_ in s.factor_list(denominator,p)[1]:
        assert s.rem(data['excluded'],factor,p)==0
    operator=(denominator*operator).applyfunc(s.cancel)
    frame,certificate=checked_kernel(operator,(p,J))
    assert certificate['rank']==(16 if degree==1 else 36)
    assert frame.rows==(4 if degree==1 else 24)
    allowed=(2*J+1)*data['excluded']
    for value in [certificate['determinant']]+certificate['free_coordinates']:
        for factor,_ in s.factor_list(value,p,J)[1]:
            assert s.Poly(allowed,p,J).rem(s.Poly(factor,p,J)).is_zero
    count=len(powers)
    matrix=s.Matrix(4,frame.rows,lambda i,j:sum(frame[j,count*i+k]
        *s.prod(variables[u] for u in indices) for k,indices in enumerate(powers)))
    return {'data':data,'parameter':p,'root_shift':J,'matrix':matrix,
            'operator':operator,'frame':frame,'certificate':certificate,
            'denominator':denominator}


def simplified_cusp_linear(linear):
    data=linear['data'];assert data['kind']=='cusp'
    T,J=data['tau'],data['root_shift'];m=2*J+1;j=J*(J+1)
    a,b,c,d,e=data['variables'];A,E=s.symbols('A E')
    change=s.eye(4);change[2,1]=1;change[2,3]=1
    L=linear['matrix']
    R1=s.Matrix([d,0,0,-c])
    R2=change*(L[:,1]-L[:,3])/(4*T*T)
    R3=change*L[:,0]
    R4=change*L[:,1]/(T*T)-m*(T-1)*R1
    M=R1.row_join(R2).row_join(R3).row_join(R4)
    M=M.subs({a:A+j*b/T**4,e:E+j*b/T**2},simultaneous=True).applyfunc(s.factor)
    assert (M[:,1]-s.Matrix([m*b,0,(T-1)*E,T*T*A-E])).applyfunc(s.cancel).is_zero_matrix
    assert (M[:,2]-s.Matrix([0,4*T*T*b,(T-1)*d,(T+1)*((3*T+1)*b-d)])).applyfunc(s.cancel).is_zero_matrix
    assert s.cancel(M[2,3]-(T-1)*(m*c-4*T*(T+1)*E-2*j*d/T**2))==0
    assert s.cancel(M[1,3]+4*(T**4*A+T**3*E+2*j*b))==0
    assert s.cancel(M[0,3]-(-4*T**3*c+m*((1-9*T*T)*b+2*T*d)))==0
    assert s.cancel(M[3,3].subs({b:0,c:0,d:0})+4*T**3*(3*T+1)*A)==0
    residual=M.subs({A:-1/T,b:0,c:0,d:0,E:1}).extract((2,3),(1,3)).det()
    assert s.factor(residual-4*T*(T-1)**2*(2*T+1))==0
    return M,(A,b,c,d,E)


def verify_cusp_source_bound(linear=None,quadratic=None):
    linear=linear or relations('cusp',1);quadratic=quadratic or relations('cusp',2)
    simplified_cusp_linear(linear)
    data=linear['data'];T,J=data['tau'],data['root_shift'];Y=data['variables']
    block=linear['matrix'].row_join(quadratic['matrix'])
    point=dict(zip(Y,(2,0,0,0,1)));point[T]=-s.Rational(1,2)
    value=block.subs(point)
    assert s.factor(value.extract((1,2),(6,23)).det())==3
    return {'scope':'cusp, T!=0,1, m=2J+1!=0, all geometric source points',
            'source_fibre_dimension_bound':2,'exceptional_tau':'-1/2',
            'exceptional_point':['2','0','0','0','1'],
            'exceptional_minor_rows':[1,2],'exceptional_minor_columns':[6,23],
            'exceptional_minor_value':'3','all_J_identity':'PASS'}
