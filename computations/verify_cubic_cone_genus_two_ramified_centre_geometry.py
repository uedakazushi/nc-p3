"""Exact input identities for the ramified centre-boundary argument.

2026-12-03 / v1. Reconstructs both candidates from the original sections;
no finite-field sampling, cached matrices, or geometric inference from ranks.
The fibre/CRT and tangent-plane arguments are proved in the companion TeX.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_ramified_scalar_base as base
import verify_cubic_cone_genus_two_ramified_scalar as source


def verify(kind):
    data = base.presentation(kind)
    Y, K = data['variables'], data['field']
    alpha = (1-3*s.sqrt(2))/2 if kind == 'node' else s.Rational(7,8)
    scale = s.Integer(1) if kind == 'node' else s.Integer(8)
    F = Y[0]*(scale*(Y[3]+alpha*Y[4]))**2 + Y[4]*(scale*(Y[1]+alpha*Y[2]))**2
    sections, _, _ = source.input_chart(kind, data['parameter'])
    sections = [source.c.expression(g, 2) for g in sections]
    value = s.expand(F.subs(dict(zip(Y, sections)), simultaneous=True))
    assert K.poly_ring(source.c.t, source.c.U, source.c.V).from_sympy(value) == 0
    boundary = {Y[1]: -alpha*Y[2], Y[3]: -alpha*Y[4]}
    column = data['L'][:,0].subs(boundary, simultaneous=True)
    ring = K.poly_ring(Y[0], Y[2], Y[4])
    assert all(ring.from_sympy(s.expand(entry)) == 0 for entry in column)
    return dict(kind=kind, cubic_input_identity=True,
                singular_plane_L_first_column_zero=True,
                coefficient_field='QQ(sqrt(2))' if kind=='node' else 'QQ')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = dict(version=1, cases=[verify(k) for k in ('node','cusp')],
                  scope='Exact two identities only; geometric argument is in the paper.')
    if args.json:
        args.json.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
    print('PASS')


if __name__ == '__main__':
    main()
