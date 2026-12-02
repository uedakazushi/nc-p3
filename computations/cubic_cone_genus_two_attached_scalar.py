"""Exact scalar H5 at the attached boundary tau=r, with the (2,3) jet.

2026-12-03 / v1.  This is the product model, not a specialization of the
distinct-base model.  Node: arbitrary r!=0 and gluing lambda=+/-1.
Cusp: r=1 and gluing lambda=0; finite nonzero r is reduced to this chart
by the stated base/fibre coordinate change in the manuscript.  All j,s
are retained, including repeated residual roots j=0 and zero normal jet.

The complete degree-one/two relation spaces are reconstructed using an
original maximal minor that is a unit on the ENTIRE parameter chart.
No scratch cache or finite sampling is used as a rank certificate.
"""
from __future__ import annotations

from itertools import combinations_with_replacement
from functools import lru_cache
import sympy as sp
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel

T,U,V=sp.symbols('t u v')
R,J,S=sp.symbols('r j s')
VARIABLES=sp.symbols('a b c d e')


def _is_unit(value, parameters, r):
    value=sp.cancel(value)
    assert value != 0
    for part in sp.fraction(value):
        if not parameters:
            assert part.is_number and part != 0
            continue
        for factor,_ in sp.factor_list(part,*parameters)[1]:
            assert sp.cancel(factor/r).is_number, (value,factor,r)


def model(kind='node', sign=1, *, centre=None, constant=J, jet=S, verify=True):
    if kind not in ('node','cusp'):
        raise ValueError(kind)
    if kind=='node' and sign not in (-1,1):
        raise ValueError('The residue condition leaves node signs +/-1.')
    r=sp.sympify(R if kind=='node' and centre is None else 1 if centre is None else centre)
    if kind=='cusp' and r != 1:
        raise ValueError('Use the proved finite-r cusp normalization first.')
    j,s=sp.sympify(constant),sp.sympify(jet)
    eps=1 if kind=='node' else 2
    lam=sp.Integer(sign) if kind=='node' else sp.Integer(0)
    delta=T**eps
    K=delta*(T-r)
    B=(T-r)**2*(lam*T+1/r**2) if kind=='node' else (T-1)**2*(1+2*T)
    g=[K*U**2,B*U*V,delta/r**eps*(U**2+s*(T-r)*U*V+j*V**2),K*V**2,B*V**2]
    k=[K*U,(1+T**3)*V if kind=='node' else V,T**eps*V,T**(eps+1)*V]
    params=tuple(sorted(set().union(*(f.free_symbols for f in g))-{T,U,V},key=sp.default_sort_key))
    old=sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3')
    A=old[0]+old[1]*T
    bb=sum(old[2+i]*T**i for i in range(4))
    cc=sum(old[6+i]*T**i for i in range(4))
    target=3 if kind=='node' else 1
    conditions=[old[2+target]-lam*old[2],old[6+target]-lam*old[6],
                bb.subs(T,r),cc.subs(T,r)-j*r**eps*A.subs(T,r),
                sp.diff(bb,T).subs(T,r)-s*r**eps*A.subs(T,r)]
    constraints=sp.Matrix(conditions).jacobian(old)
    selected=[3,4,5,7,9] if kind=='node' else [3,4,5,7,8]
    constraint_minor=sp.factor(constraints[:,selected].det())
    frame_monomials=[T**(eps+1)*U**2,T**eps*U**2,U*V,T**(eps+1)*V**2,V**2]
    frame=sp.Matrix([[sp.Poly(f,T,U,V).coeff_monomial(mon) for f in g] for mon in frame_monomials])
    frame_minor=sp.factor(frame.det())
    a,b,c,d,e=VARIABLES
    AA=a+j*d
    F=a*e**2-b**2*d
    w=sp.symbols('w')
    C=r**eps*c-s*d*w
    H= (r**3*e*C**2+r**2*e*AA*C-d*(1+lam*r**3)*AA*C-lam*r**2*d*AA**2
        if kind=='node' else e*(C+AA)**2-d*AA*(3*C+2*AA))
    H=sp.Poly(sp.expand(H),w)
    H0=sp.expand(H.nth(0)+H.nth(2)*a/d)
    H1=sp.expand(H.nth(1))
    data={'kind':kind,'sign':sign,'r':r,'constant':j,'jet':s,'lambda':lam,'weight':eps,
          'parameters':params,'source_variables':(T,U,V),'variables':VARIABLES,
          'inputs':list(map(sp.factor,g)),'old_kernel':k,'K':K,'B':sp.factor(B),
          'constraints':constraints,'constraint_columns':selected,
          'constraint_minor':constraint_minor,'input_frame_minor':frame_minor,
          'F':F,'A_shifted':AA,'normalization_variable':w,'H0':H0,'H1':H1}
    if verify:
        _is_unit(constraint_minor,params,r)
        _is_unit(frame_minor,params,r)
        for f in g:
            p=sp.Poly(f,T,U,V)
            coefficients=[p.coeff_monomial(T**(eps+i)*U**2) for i in range(2)]
            coefficients += [p.coeff_monomial(T**i*U*V) for i in range(4)]
            coefficients += [p.coeff_monomial(T**i*V**2) for i in range(4)]
            assert all(sp.cancel(x)==0 for x in constraints*sp.Matrix(coefficients))
        sub=dict(zip(VARIABLES,g))
        assert sp.factor(F.subs(sub,simultaneous=True))==0
        assert sp.factor((H0+H1*w).subs(sub,simultaneous=True).subs(w,U/V))==0
    return data


def original_operator(data,degree,*,input_only=False):
    powers=list(combinations_with_replacement(range(5),degree))
    polys=[];monomials=set()
    for k in ([sp.Integer(1)] if input_only else data['old_kernel']):
        for indices in powers:
            p=sp.Poly(sp.expand(k*sp.prod(data['inputs'][i] for i in indices)),T,U,V)
            polys.append(p.as_dict());monomials.update(p.monoms())
    monomials=sorted(monomials)
    operator=sp.Matrix([[p.get(mon,0) for p in polys] for mon in monomials])
    denominator=sp.lcm([sp.denom(x) for x in operator])
    _is_unit(denominator,data['parameters'],data['r'])
    operator=(operator*denominator).applyfunc(sp.cancel)
    return operator,monomials,powers,denominator


def linear_relations(data):
    """Explicit complete linear frame, returned in the original old-kernel basis."""
    a,b,c,d,e=VARIABLES
    r,j,s=data['r'],data['constant'],data['jet']
    if data['kind']=='cusp' or data['sign']==1:
        P=sp.eye(4)
        if data['kind']=='node':
            P[1,2]=r*r-2/r
            P[1,3]=1/r**2-2*r
        else:
            P[1,2]=-3;P[1,3]=2
        P[3,2]=-r
        L=sp.Matrix([[b,0,-e,-s*d],[-a,d,0,0],[0,0,0,-a-j*d],
                     [0,-e,b,r**data['weight']*c]])
        raw=P.T*L
        assert sp.factor(P.det())==1
        assert sp.factor(L.det()+(a+j*d)*data['F'])==0
        data['adapted_kernel_change']=P
        data['adapted_linear']=L
    else:
        raw=sp.Matrix([
            [e,r*(b*r-2*d*s),-d*s,0],
            [0,r*r*(a+2*c*r*r),0,d*r*r],
            [b*r,-r*(a*r**3-2*a-2*b*r**3*s+2*c*r**5+2*c*r*r-2*d*j+2*e*j*r*r),
             -a-c*r*r-d*j,-r**3*(d*r-e)],
            [-b,-4*a*r**3-a+2*b*r**3*s-4*d*j*r**3,c*r,-d+e*r*r]])
        expected=-4*r**3*(e*data['H0']+b*data['H1'])+r**4*(-a-j*d+4*d*r*r*s*s)*data['F']
        assert sp.factor(raw.det()-expected)==0
    sub=dict(zip(VARIABLES,data['inputs']))
    for column in range(4):
        assert sp.factor(sum(raw[i,column].subs(sub,simultaneous=True)*data['old_kernel'][i]
                             for i in range(4)))==0
    return raw.applyfunc(sp.factor)


def _minor_from_seed(data,degree,seed,*,input_only=False):
    operator,mons,powers,denominator=original_operator(data,degree,input_only=input_only)
    seed_operator,seed_mons,_,_=original_operator(seed,degree,input_only=input_only)
    certificate={}
    polynomial_kernel(seed_operator,seed['parameters'],certificate=certificate)
    rows=[mons.index(seed_mons[i]) for i in certificate['rows']]
    columns=certificate['columns']
    domain=sp.QQ.poly_ring(*data['parameters'])
    selected=operator.extract(rows,columns).to_DM().convert_to(domain)
    determinant=selected.det()
    return operator,mons,powers,denominator,rows,columns,selected,determinant


def relations(kind='node',degree=1,sign=1,*,centre=None,constant=J,jet=S):
    if degree not in (1,2):
        raise ValueError('Only the complete linear and quadratic frames are used.')
    data=model(kind,sign,centre=centre,constant=constant,jet=jet)
    seed=model(kind,sign,centre=data['r'],constant=0,jet=0)
    operator,mons,powers,denominator,rows,columns,square,determinant=_minor_from_seed(data,degree,seed)
    determinant=sp.factor(square.domain.to_sympy(determinant))
    expected=(data['sign']*data['r']**35 if degree==1 else data['r']**149) if kind=='node' else (2 if degree==1 else -24)
    assert sp.expand(determinant-expected)==0
    _is_unit(determinant,data['parameters'],data['r'])
    rank=len(columns)
    assert rank==(16 if degree==1 else 36)
    free=[i for i in range(operator.cols) if i not in columns]
    rhs=-operator.extract(rows,free).to_DM().convert_to(square.domain)
    numerator,solve_denominator=square.solve_den(rhs)
    values=numerator.to_list()
    basis=[];free_coefficients=[]
    for q,free_column in enumerate(free):
        row=[square.domain.zero]*operator.cols
        for i,column in enumerate(columns):row[column]=values[i][q]
        row[free_column]=solve_denominator
        common=square.domain.zero
        for value in row:common=square.domain.gcd(common,value)
        row=[square.domain.exquo(value,common) for value in row]
        row=[square.domain.to_sympy(value) for value in row]
        _is_unit(row[free_column],data['parameters'],data['r'])
        free_coefficients.append(row[free_column]);basis.append(row)
    frame=sp.Matrix(basis)
    assert (operator.to_DM().convert_to(square.domain)*frame.T.to_DM().convert_to(square.domain)).is_zero_matrix
    count=len(powers)
    matrix=sp.Matrix(4,frame.rows,lambda i,q:sum(frame[q,count*i+k]*sp.prod(VARIABLES[z] for z in inds)
                                              for k,inds in enumerate(powers)))
    return {'data':data,'parameters':data['parameters'],'operator':operator,'monomials':mons,
            'powers':powers,'matrix':matrix,'frame':frame,'denominator':denominator,
            'certificate':{'rank':rank,'rows':rows,'columns':columns,'determinant':determinant,
                           'free_columns':free,'free_coordinates':free_coefficients,
                           'original_maximal_minor_recomputed':True,'complete_on_entire_parameter_chart':True}}
