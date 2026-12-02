#!/usr/bin/env python3
"""Exact scalar boundary lines over QQ(sqrt(11)) and QQ(sqrt(41)).

2026-12-03 / v1. Cover every a != 0 on node 8*lambda^2+4*lambda-5=0
and cusp 2*lambda^2+7*lambda+1=0 using the centres e2 and e0+e1.
Regenerate the full polynomial relations and symmetrizer minors over
QQ(lambda,a), then take exact gcds of the specialized centre/minor
products in the indicated number field. Galois conjugation covers the
second root in each case. No scratch cache or numerical rank bound is used.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import sympy as s
from cubic_cone_genus_two_moving_jet import JET
import verify_cubic_cone_genus_two_moving_jet_duality as duality
from verify_cubic_cone_genus_two_moving_jet_quadratic_lines import (
    specialize_polynomial,
)

CASES=[('node',11,-1,'8*lambda**2+4*lambda-5',(17,23),13),
       ('cusp',41,-7,'2*lambda**2+7*lambda+1',(6,23),3)]
CENTRES=([0,0,1,0,0],[1,1,0,0,0])


def check_case(kind,radical,offset,equation,degrees,exponent):
    start=time.monotonic()
    field=s.QQ.algebraic_field(s.sqrt(radical))
    ring=field.poly_ring(JET)
    parameter=(offset+s.sqrt(radical))/4
    gcd=ring.zero
    certificates=[]
    for centre,degree in zip(CENTRES,degrees):
        data=duality.analyze(kind,0,centre=centre)
        determinant=specialize_polynomial(data['centre_determinant'],field,parameter)
        certificate=data['symmetrizer_certificate']
        minor=specialize_polynomial(certificate['determinant'],field,parameter)
        assert determinant and minor
        product=determinant*minor
        assert product.degree()==degree
        gcd=ring.gcd(gcd,product)
        gcd=ring.quo(gcd,ring(gcd.LC))
        certificates.append(dict(centre=centre,
            centre_determinant=str(ring.to_sympy(determinant)),
            specialized_product_degree=int(product.degree()),
            symmetrizer_minor_rows=certificate['rows'],
            symmetrizer_minor_columns=certificate['columns'],
            ordinary_coefficient_identity='PASS over QQ[lambda,a]'))
    assert gcd==ring.from_sympy(JET**exponent)
    print('PASS',kind,equation,'all a != 0; monic gcd a**'+str(exponent),flush=True)
    return dict(kind=kind,off_diagonal=0,parameter_equation=equation,
        chosen_parameter=str(parameter),
        coefficient_field='QQ(sqrt('+str(radical)+'))',
        conjugate_parameter=str((offset-s.sqrt(radical))/4),
        centre_certificates=certificates,monic_product_gcd='a**'+str(exponent),
        all_nonzero_jet_parameters_excluded=True,
        seconds=round(time.monotonic()-start,3))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--kind',choices=['node','cusp','all'],default='all')
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    results=[check_case(*case) for case in CASES
             if args.kind=='all' or case[0]==args.kind]
    if args.json:
        args.json.write_text(json.dumps(dict(
            schema='nc-p3-moving-jet-scalar-quadratic-boundary-v1',
            date='2026-12-03',results=results),indent=2)+'\n')
    print('PASS: both conjugate roots on each indicated line',flush=True)


if __name__=='__main__':
    main()
