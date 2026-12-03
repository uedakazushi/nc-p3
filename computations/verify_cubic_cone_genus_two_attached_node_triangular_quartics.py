#!/usr/bin/env python3
"""Original quartic bounds on three attached-node triangular loci.

2026-12-03 / v1. Common-root family: uniform bound 7, with only r,u
inverted and all s,z retained. In the normalized s=1 zero-cubic branch:
u=-1/r with the displayed v,j gives bound 11, and r=u=+/-i,v=0,j
arbitrary also gives bound 11. These are statements on the displayed
families; their coverage by allowed coordinate changes is proved separately.

The Q(i)(j) computation uses restriction of scalars: for M=A+iB,
[[A,-B],[B,A]] has twice the generic rank and nullity over Q(j).
All original rows are checked. Generic rank upper bounds then extend to
every specialization, without asserting survival of the chosen kernel basis.
"""
from __future__ import annotations
import argparse,json
from itertools import combinations_with_replacement
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify():
    r,u,v,j,s=source.r,source.u,source.v,source.j,source.jet
    z=sp.symbols('z');uv=-1/r;B=r**3+uv
    cases=[('common_root',{v:-(u-1/u)*z,j:-z**2},(r,u),7),
        ('zero_cubic_main',{u:uv,v:-r*B*(uv**2-1)/2,j:r**2*B*(1-uv**4)/(4*uv),s:1},(r,),11),
        ('zero_cubic_imaginary',{r:sp.I,u:sp.I,v:0,s:1},(),11)]
    results={}
    for name,substitution,units,bound in cases:
        data=source.model('node','triangular')
        data['inputs']=[sp.cancel(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
        data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
            -set(data['source_variables']),key=sp.default_sort_key));data['unit_factors']=units
        imaginary=name=='zero_cubic_imaginary'
        if imaginary:
            assert data['parameters']==(j,)
            powers=list(combinations_with_replacement(range(5),4))
            polynomials=[sp.Poly(sp.expand(sp.prod(data['inputs'][i] for i in inds)),*data['source_variables']) for inds in powers]
            monomials=sorted(set().union(*(p.monoms() for p in polynomials)))
            complex_matrix=sp.Matrix([[p.coeff_monomial(mon) for p in polynomials] for mon in monomials])
            conjugate=complex_matrix.xreplace({sp.I:-sp.I})
            real=((complex_matrix+conjugate)/2).applyfunc(sp.expand)
            imag=((complex_matrix-conjugate)/(2*sp.I)).applyfunc(sp.expand)
            assert (complex_matrix-real-sp.I*imag).applyfunc(sp.expand).is_zero_matrix
            operator=real.row_join(-imag).col_join(imag.row_join(real));denominator=1
            assert complex_matrix.shape==(97,70) and operator.shape==(194,140)
        else:
            operator,powers,denominator,monomials=source.relation_operator(data,4,False)
            assert operator.shape==(97,70)
        certificate={}
        frame,context=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
            native=True,verbose=True,name='attached_node_triangular_'+name)
        multiplicity=2 if imaginary else 1
        assert certificate['rank']==multiplicity*(70-bound)
        assert len(frame)==multiplicity*bound and certificate['original_operator_kernel_verified']
        assert source.unit_on_chart(denominator,units)
        results[name]=dict(parameters=list(map(str,data['parameters'])),
            substitution={str(key):str(value) for key,value in substitution.items()},
            original_shape=[97,70],verified_shape=list(operator.shape),
            verified_generic_rank=certificate['rank'],rank_multiplier=multiplicity,
            uniform_quartic_lower_bound=bound,denominator=str(denominator),
            original_kernel_identities=True,conjugate_r_minus_i_included=imaginary,
            rank_specialization_not_frame_specialization=True)
        print(name,'uniform original quartic bound',bound,'PASS',flush=True)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();results=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
