#!/usr/bin/env python3
"""Original attached-node common-root quartic lower bounds 7 and 9.

2026-12-03 / v1. The original 97x70 coefficient operator is rebuilt on
each integral common-root chart. Its exact generic polynomial kernel is
verified in every original row. Rank semicontinuity gives a UNIFORM lower
bound; no particular generic frame is asserted independent on the boundary.
Only r (and the nonzero characteristic root X in the one-line chart) is
inverted. The zero-jet stratum and root collisions are retained.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_attached_general as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify():
    X=sp.symbols('X');r,u,w,j=source.r,source.u,source.w,source.j
    answer={}
    for name,substitution,units,expected in [
        ('one_line',{w:X+1/X-u,j:-(u-X)**2},(r,X),63),
        ('two_lines',{w:u,j:1-u**2},(r,),61)]:
        data=source.model('node','normalized')
        data['inputs']=[sp.cancel(f.subs(substitution,simultaneous=True)) for f in data['inputs']]
        data['parameters']=tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
            -set(data['source_variables']),key=sp.default_sort_key))
        data['unit_factors']=units
        operator,powers,denominator,monomials=source.relation_operator(data,4,False)
        certificate={}
        frame,context=polynomial_kernel_flint(operator,data['parameters'],certificate=certificate,
            native=True,verbose=True,name='attached_node_'+name)
        assert operator.shape==(97,70)
        assert certificate['rank']==expected
        assert len(frame)==70-expected
        assert source.unit_on_chart(denominator,units)
        answer[name]=dict(original_shape=list(operator.shape),generic_rank=expected,
            uniform_quartic_lower_bound=70-expected,denominator=str(denominator),
            parameters=[str(x) for x in data['parameters']],
            original_kernel_identities=True,rank_specialization_not_frame_specialization=True,
            includes_zero_jet_and_repeated_root=True)
        print(name,'uniform lower bound',70-expected,'PASS',flush=True)
    return answer


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--json',type=Path)
    args=parser.parse_args();result=verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
