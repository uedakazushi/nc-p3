#!/usr/bin/env python3
"""Universal-relation proofs of nonempty open noncyclic support bounds.

No generic full-kernel assumption.  Use the already verified universal 4
linear original relations L, one original quadratic q_N for the node,
and four polynomial original quadratics for the cusp.  At the exact
rational points node (r,tau,u,w,h)=(1,2,3,7,5) and cusp
(r,tau,u,v,h)=(1,2,3,11,5), the projective minor scheme has length 8.  Its standard monomial decomposition is checked below, not
inferred by seeing finitely many equal Hilbert values.  At every parameter,
the ideal is contained in m_Pa^2, hence contributes a fixed length 5.
Properness and fibre-length upper semicontinuity give an open neighbourhood
where the noncyclic source support has at most Pa plus 3 other points.

2026-12-03 / v1.  Python 3, SymPy; run with computations on PYTHONPATH.
"""
from __future__ import annotations
import argparse
from itertools import combinations, product
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_nontriangular_infinite_source as m


def cusp_witnesses(data):
    from itertools import combinations_with_replacement
    from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
    source=data['source_variables'];params=data['parameters']
    ground=s.QQ.poly_ring(*params)
    ip=[s.Poly(f,*source) for f in data['inputs']]
    den=s.lcm([s.denom(x) for f in ip for x in f.coeffs()])
    assert m.unit_on_chart(den,'cusp')
    inputs=[s.Poly(s.expand(f*den),*source,domain=ground) for f in data['inputs']]
    kappas=[s.Poly(f,*source,domain=ground) for f in data['old_kernel']]
    powers=list(combinations_with_replacement(range(5),2));polys=[];mons=set()
    for kappa in kappas:
        for i,j in powers:
            p=kappa*inputs[i]*inputs[j];polys.append(p.as_dict());mons.update(p.monoms())
    mons=sorted(mons);D=s.Matrix([[p.get(mon,0) for p in polys] for mon in mons])
    cert={};basis=polynomial_kernel(D,params,certificate=cert)
    assert D.shape==(48,60) and basis.rows==24 and cert['rank']==36
    assert s.factor(cert['determinant']+4*m.h*m.tau**303*m.v*(m.tau-1)**7)==0
    assert cert['free_columns']==[2,5,7,8,10,11,12,13,24,25,31,33,35,36,38,40,47,50,51,52,53,54,55,56]
    chosen=[22,18,8,6]
    witness=s.Matrix(4,4,lambda i,j:sum(basis[chosen[j],15*i+k]*
        s.prod(m.VARIABLES[q] for q in indices) for k,indices in enumerate(powers)))
    return witness,{'generic_operator_rank':36,'generic_kernel_dimension':24,
                    'maximal_minor':'-4*h*tau^303*v*(tau-1)^7',
                    'selected_polynomial_kernel_rows':chosen}


def verify(kind):
    a,b,c,d,e=m.VARIABLES
    L=m.linear_relations(kind);data=m.model(kind)
    if kind=='node':q=m.quadratic_witness(kind);frame_info={}
    else:q,frame_info=cusp_witnesses(data)
    linear_den=m.original_identities(data,L,1)
    quadratic_den=m.original_identities(data,q,2)
    pa={a:1,b:0,c:0,d:0,e:0}
    assert q.subs(pa).is_zero_matrix
    assert L.subs(pa)[:,1:].is_zero_matrix
    assert L.subs(pa)[1,0]==(m.r**2*m.tau if kind=='node' else m.tau**6)
    parameter=({m.r:1,m.tau:2,m.u:3,m.w:7,m.h:5} if kind=='node' else {m.tau:2,m.u:3,m.v:11,m.h:5})
    T=s.Matrix.hstack(L,q).subs(parameter)
    equations=[]
    for rows in combinations(range(4),3):
        for cols in combinations(range(T.cols),3):
            f=s.Poly(T.extract(rows,cols).det(),*m.VARIABLES,domain=s.QQ)
            assert f.is_zero or f.is_homogeneous
            if not f.is_zero:equations.append(f.primitive()[1].as_expr())
    G=s.groebner(equations,*m.VARIABLES,order='grevlex')
    leading=tuple(p.LM(order=G.order).exponents for p in G.polys)
    def standard(mon):
        return not any(all(x>=y for x,y in zip(mon,lead)) for lead in leading)
    # The exponents at which further increases do not change divisibility.
    maximum=tuple(max(mon[i] for mon in leading) for i in range(5))
    assert maximum==(2,3,4,3,3)
    # b^3 and c^4 exclude all larger b,c.  Regions a>=2,d>=3,e>=3
    # are disjoint among standard monomials; their exponent tails are fixed.
    assert not standard((0,3,0,0,0))
    assert not standard((0,0,4,0,0))
    assert not standard((2,0,0,3,0))
    assert not standard((2,0,0,0,3))
    assert not standard((0,0,0,3,3))
    a_tail=[];d_tail=[];e_tail=[];finite=[]
    for b0,c0,d0,e0 in product(range(3),range(4),range(3),range(3)):
        if standard((2,b0,c0,d0,e0)):a_tail.append((b0,c0,d0,e0))
    for a0,b0,c0,e0 in product(range(2),range(3),range(4),range(3)):
        if standard((a0,b0,c0,3,e0)):d_tail.append((a0,b0,c0,e0))
    for a0,b0,c0,d0 in product(range(2),range(3),range(4),range(3)):
        if standard((a0,b0,c0,d0,3)):e_tail.append((a0,b0,c0,d0))
    for mon in product(range(2),range(3),range(4),range(3),range(3)):
        if standard(mon):finite.append(mon)
    assert set(a_tail)=={(0,0,0,0),(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)}
    assert d_tail==[(0,0,0,0)]
    assert set(e_tail)=={(0,0,0,0),(0,0,0,1)}
    t=s.symbols('t')
    finite_series=s.expand(sum(t**sum(mon) for mon in finite))
    assert finite_series==1+5*t+14*t**2+12*t**3
    series=finite_series+(t**2+6*t**3+t**4)/(1-t)
    assert s.cancel(series-(1+5*t+15*t**2+19*t**3+8*t**4/(1-t)))==0
    return {'date':'2026-12-03','version':1,'status':'PASS','kind':kind,
            'quadratic_witness_frame':frame_info,
            'scope':'one finite root h and one infinity; g12=1; required residue equation',
            'domain':('r*tau*(r-tau)!=0' if kind=='node' else 'r=1; tau*(tau-1)!=0'),
            'parameter_point':{str(k):int(v) for k,v in parameter.items()},
            'universal_original_linear_denominator':linear_den,
            'universal_original_quadratic_denominator':quadratic_den,
            'sample_determinantal_ideal':'I3([L|selected original quadratics])',
            'sample_homogeneous_groebner_basis_size':len(G.polys),
            'standard_finite_part':str(finite_series),
            'standard_infinite_tail_numerator':'t^2+6*t^3+t^4',
            'sample_hilbert_series':'1+5*t+15*t^2+19*t^3+8*t^4/(1-t)',
            'sample_projective_scheme_length':8,
            'universal_fixed_Pa_first_neighbourhood_length':5,
            'nonempty_open_source_noncyclic_support_bound':4,
            'full_kernel_completeness_required':False,
            'all_parameter_support_bound_claimed':False}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args();result={'date':'2026-12-03','version':1,'results':[]}
    for kind in ('node','cusp'):
        result['results'].append(verify(kind))
        print(kind+': PASS; universal original relations, exact sample length 8, fixed length 5 at Pa, open NC support <=4.',flush=True)
    if args.json:args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
