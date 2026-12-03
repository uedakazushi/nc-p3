#!/usr/bin/env python3
"""Fibre scaling and the complete normalized (1,3) input charts.

2026-12-03 / v1. Check the transformed original seven conditions and old
kernel, not just the determinant formula. The square-root choice used to
set beta=1 is justified over the algebraically closed characteristic-zero
ground field in the corresponding geometric normalization lemma.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_node_one_three as source


def verify():
    rho = sp.symbols('rho')
    g11, g12, g21, g22 = source.g11, source.g12, source.g21, source.g22
    G = sp.Matrix([[g11, g12], [g21, g22]])
    upper = sp.diag(rho, 1)
    scalings = {}
    for pattern in ('separate', 'chain'):
        data = source.model(pattern, 'mixed')
        lower = sp.diag(rho, 1) if pattern == 'separate' else sp.diag(1, rho**3)
        new_G = upper*G*lower.inv()
        substitution = {g11: new_G[0, 0], g12: new_G[0, 1],
                        g21: new_G[1, 0], g22: new_G[1, 1],
                        source.eta_A: source.eta_A/rho}
        if pattern == 'separate':
            substitution[source.alpha] = source.alpha/rho
            substitution[source.lam] = rho*source.lam
            source.zero(new_G.det()-G.det())
        else:
            substitution[source.beta] = source.beta*rho**2
            source.zero(new_G.det()-G.det()/rho**2)
            source.zero((new_G.det()-source.r/(source.beta*rho**2)).subs(
                g22, (source.r/source.beta+g12*g21)/g11))
        transformed = [sp.cancel(f.subs(source.U, rho*source.U)) for f in data['inputs']]
        coefficient_frame = sp.Matrix.hstack(*[source.coefficients(f) for f in transformed])
        target = data['constraints'].subs(substitution, simultaneous=True)
        source.zero(target*coefficient_frame)
        old_kernel = sp.Matrix(data['old_kernel'])
        source.zero(old_kernel.subs(source.U, rho*source.U)-sp.diag(rho, 1, 1, 1)*old_kernel)
        scalings[pattern] = dict(lower_terminal=str(lower), upper_terminal=str(upper),
            transformed_G=str(new_G), original_constraints=True, original_kernel=True,
            determinant_multiplier='1' if pattern == 'separate' else 'rho^-2')

    charts = {}
    cases = [('separate', 'nontriangular', 'g12'), ('separate', 'triangular', 'g11'),
             ('chain', 'general', 'g11'), ('chain', 'general', 'g12'),
             ('chain', 'nontriangular', 'g12'), ('chain', 'triangular', 'g11')]
    for pattern, joint, matrix_chart in cases:
        data = source.normalized_model(pattern, joint, matrix_chart)
        key = pattern+'_'+joint+'_'+matrix_chart
        charts[key] = dict(parameters=list(map(str, data['parameters'])),
            unit_factors=list(map(str, data['unit_factors'])),
            joint_matrix=str(data['joint_matrix']),
            frame_minor=str(data['frame_minor']), constraint_minor=str(data['constraint_minor']),
            exact_original_H5=True)
        print(key, 'normalized original H5 PASS', flush=True)
    return dict(scaling=scalings, normalized_charts=charts,
                chain_beta_one_covers_by_algebraic_square_root=True,
                separate_nontriangular_g12_one_covers=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = verify()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(results, ensure_ascii=False, indent=2)+'\n')
