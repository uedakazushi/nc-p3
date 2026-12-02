#!/usr/bin/env python3
"""Uniform e(C)=0 exclusion identities, one finite h and one infinity.

2026-12-03 / v1. Node all r*tau*(r-tau)!=0. Cusp r=1 and
tau*(tau-1)!=0; transport to moving r is a separate manuscript argument.
No complete quadratic frame, generic specialization or sample cache is used.
"""
import argparse
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source


def verify(kind):
    data = source.model(kind)
    t, U, V = data['source_variables']
    a, b, c, d, e = data['variables']
    tau, r, u = source.tau, source.r, source.u
    beta = [sp.expand(g).coeff(U, 1).coeff(V, 1) for g in data['inputs'][1:]]
    assert beta[3] == 0
    matrix = sp.Matrix([[sp.expand(p).coeff(t, i) for p in beta[:3]] for i in range(4)])
    rows = (0, 1, 2)
    minor = sp.factor(matrix[list(rows), :].det())
    assert minor == (r**2 if kind == 'node' else 1)
    R = r if kind == 'node' else sp.Integer(1)
    assert all(sp.factor(p.subs(t, R)) == 0 for p in beta)
    old = [sp.cancel(g/V) for g in data['old_kernel'][1:]]
    jet = sp.Matrix([[p.subs(t, R) for p in old],
                     [sp.diff(p, t).subs(t, R) for p in old]])
    jet_minor = sp.factor(jet[:, [1, 2]].det())
    assert jet_minor == (r**2 if kind == 'node' else 1)
    if kind == 'node':
        line = sp.Matrix([r**2, r**4-2*r, 1-2*r**3])
        q = (t-r)**2*(r**2*t+1)
        ell = b*r*tau-c*(r**3+r**2*tau-1)+d*r*(r-tau*u)
        determinant_expected = c**2*tau**5*ell**2
    else:
        line = sp.Matrix([1, -3, 2])
        q = (t-1)**2*(2*t+1)
        ell = b*tau+2*c-d*(tau*u-tau+1)
        determinant_expected = c**2*tau**18*ell**2
    assert (jet*line).applyfunc(sp.factor).is_zero_matrix
    assert sp.expand(sum(v*p for v, p in zip(line, old))-q) == 0
    beta_ell = sum(sp.diff(ell, x)*p for x, p in zip((b, c, d, e), beta))
    assert sp.cancel(beta_ell+(tau-t)*q/(t-R)) == 0
    L = source.linear_relations(kind)
    ring = sp.QQ.poly_ring(*(data['parameters']+(a,b,c,d)))
    determinant = L.subs(e, 0).to_DM().convert_to(ring).det().as_expr()
    assert sp.expand(determinant-determinant_expected) == 0
    return {'kind': kind, 'scope': 'all parameters in one finite-h plus infinity chart',
            'beta_basis_minor': str(minor), 'double_zero_jet_minor': str(jet_minor),
            'ell': str(ell), 'determinant_at_e_zero': str(determinant_expected),
            'full_quadratic_kernel_required': False, 'double_infinity_included': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    results = []
    for kind in ('node', 'cusp'):
        results.append(verify(kind))
        print('PASS', kind, 'uniform centre e=0 exclusion identities.', flush=True)
    if args.json:
        args.json.write_text(json.dumps({'date': '2026-12-03', 'version': 1,
                'arithmetic': 'exact polynomial identities', 'results': results},
                ensure_ascii=False, indent=2)+'\n')


if __name__ == '__main__':
    main()
