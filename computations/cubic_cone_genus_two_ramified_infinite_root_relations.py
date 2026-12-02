"""Original polynomial relation operators for the one-infinite-root chart.

2026-12-03 / v1.  No cached matrices or numerical samples are used.
The kernel certificate is generic; any factors beyond the explicit
geometric exclusions must be treated separately by the caller.
"""
from __future__ import annotations
from itertools import combinations_with_replacement
import sympy as s
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel
from cubic_cone_genus_two_ramified_infinite_root import standard_model,RPAR,LAM,TAU


def substitution_operator(data,degree,with_old=False):
    """Rows: sorted (t,U,V) exponents; columns: kernel index, then input tuple."""
    powers=list(combinations_with_replacement(range(5),degree))
    factors=data['old_kernel'] if with_old else [s.Integer(1)]
    polynomials=[];monomials=set()
    for factor in factors:
        for indices in powers:
            poly=s.Poly(s.expand(factor*s.prod(data['inputs'][i] for i in indices)),
                        *data['source_variables'])
            polynomials.append(poly.as_dict());monomials.update(poly.monoms())
    monomials=sorted(monomials)
    matrix=s.Matrix([[poly.get(mon,0) for poly in polynomials] for mon in monomials])
    denominator=s.lcm([s.denom(entry) for entry in matrix])
    return (denominator*matrix).applyfunc(s.cancel),powers,monomials,denominator


def relations(kind='node',finite_root=0,degree=1,verify_model=False,verbose=False,
              multiplier=1):
    data=standard_model(kind,product=finite_root,multiplier=multiplier,verify=verify_model)
    parameters=(RPAR,LAM) if kind=='node' else (TAU,)
    operator,powers,monomials,denominator=substitution_operator(data,degree,True)
    certificate={}
    frame=polynomial_kernel(operator,parameters,certificate=certificate,
                            verbose=verbose,name=f'infinity-{kind}-h{finite_root}-degree{degree}')
    selected=operator.extract(certificate['rows'],certificate['columns'])
    actual=selected.to_DM().convert_to(s.QQ.poly_ring(*parameters)).det().as_expr()
    assert s.expand(actual-certificate['determinant'])==0
    variables=data['variables'];count=len(powers)
    matrix=s.Matrix(4,frame.rows,lambda i,j:s.factor(sum(frame[j,count*i+k]
        *s.prod(variables[u] for u in indices) for k,indices in enumerate(powers))))
    return {'data':data,'parameters':parameters,'matrix':matrix,'operator':operator,
            'frame':frame,'certificate':certificate,'denominator':denominator,
            'powers':powers,'monomials':monomials}
