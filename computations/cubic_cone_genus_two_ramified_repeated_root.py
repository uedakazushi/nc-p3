#!/usr/bin/env python3
"""Direct H5 for finite residual double roots in the ramified scalar branches.

2026-12-03 / v1.  Node: r!=0, lambda!=0,+/-1, tau=r/lambda^2.
Cusp: r=1, T!=0,1, lambda=(T-1)/(2T); finite nonzero r is covered
by the existing base-coordinate normalization.  The residual cluster is
(t-tau,(U/V-h)^2), namely the mother-line tangent first infinitely-near
point forced by the existing low-centre proximity theorem.  No arbitrary
transverse proximity direction or tau=r jet is silently included.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as s
from cubic_cone_genus_two_ramified_moving_r import model as node_model
from cubic_cone_genus_two_ramified_residual_roots import model as distinct_model
from cubic_cone_genus_two_ramified_residual_root_support import assert_denominator_supported

ROOT = s.symbols('h')


def model(kind='node', root=ROOT, verify=True):
    if kind not in ('node', 'cusp'):
        raise ValueError('kind must be node or cusp')
    root = s.sympify(root)
    template = node_model(verify=False) if kind == 'node' else distinct_model('cusp', verify=False)
    initial = template['inputs'] if kind == 'node' else template['inputs_J']
    r = template['r'] if kind == 'node' else s.Integer(1)
    parameter = template['parameter']
    parameter_symbol = parameter if kind == 'node' else template['parameter_symbol']
    tau, eps = template['tau'], template['weight']
    n, rho, sigma, eta, zeta = template['constants']
    t, U, V = template['source_variables']
    a, b, c, d, e = template['variables']
    v = template['normalization_variable']
    m, j = 2*root, root**2
    inputs = initial[:4]+[-n*(t-r)*U**2+m*t**eps*(t-r)*U*V
                          -j*(tau-r)*t**(2*eps)*V**2/n]
    inputs = list(map(s.factor, inputs))
    AA, EE = a-j*b/n**2, e-j*b/n
    ell = n*rho*AA-sigma*EE
    K = n*n*AA*AA-m*m*a*b-n*eta*AA*EE+zeta*EE*EE
    B = (2*n*AA-eta*EE)*d+rho*b*EE
    F = a*d*d+b*c*c
    H = d*K+b*EE*ell+m*b*B*v
    quartics = [d*d*K+b*d*EE*ell+m*b*c*B,
                c*d*K+b*c*EE*ell-m*a*d*B,
                c*c*K-a*d*EE*ell-m*a*c*B,
                -ell*(d*K+b*EE*ell)-m*m*rho*a*b*B
                    +m*b*c*(rho*K-ell*(2*n*AA-eta*EE))]
    old = s.symbols('A0 A1 b0 b1 b2 b3 d0 d1 d2 d3')
    A = old[0]+old[1]*t
    bb = sum(old[2+i]*t**i for i in range(4))
    dd = sum(old[6+i]*t**i for i in range(4))
    target = 3 if kind == 'node' else 1
    conditions = [old[2+target]-parameter*old[2], old[6+target]-parameter*old[6],
                  bb.subs(t, r), bb.subs(t, tau)+m*A.subs(t, tau),
                  n*dd.subs(t, tau)-j*A.subs(t, tau)]
    constraints = s.Matrix(conditions).jacobian(old)
    columns = [3, 4, 5, 7, 9] if kind == 'node' else [3, 4, 5, 7, 8]
    constraint_minor = s.factor(constraints[:, columns].det())
    frame_monomials = [U**2, t*U**2, U*V, t**eps*V**2, t**(2*eps+1)*V**2]
    frame = s.Matrix([[s.Poly(g, t, U, V).coeff_monomial(mon) for g in inputs]
                       for mon in frame_monomials])
    frame_minor = s.factor(frame.det())
    base_parameters = (r, parameter_symbol) if kind == 'node' else (parameter_symbol,)
    parameters = base_parameters+tuple(sorted(root.free_symbols-set(base_parameters), key=s.default_sort_key))
    excluded = template['excluded']
    if verify:
        for minor in (constraint_minor, frame_minor):
            for part in s.fraction(s.cancel(minor)):
                assert_denominator_supported(part, excluded, parameters)
        assert constraint_minor != 0 and frame_minor != 0
        assert not constraint_minor.has(ROOT) and not frame_minor.has(ROOT)
        substitution = dict(zip(template['variables'], inputs))
        for g in inputs:
            polynomial = s.Poly(g, t, U, V)
            coefficients = [polynomial.coeff_monomial(t**i*U**2) for i in range(2)]
            coefficients += [polynomial.coeff_monomial(t**i*U*V) for i in range(4)]
            coefficients += [polynomial.coeff_monomial(t**(eps+i)*V**2) for i in range(4)]
            assert (constraints*s.Matrix(coefficients)).applyfunc(s.factor).is_zero_matrix
        assert s.factor(F.subs(substitution, simultaneous=True)) == 0
        assert s.factor(H.subs(substitution, simultaneous=True).subs(v, U/(t**eps*V))) == 0
        for G in quartics:
            assert s.factor(G.subs(substitution, simultaneous=True)) == 0
        assert s.factor(inputs[1]-t**(2*eps)*(t-tau)*V**2) == 0
        assert s.factor(inputs[4].subs(t, tau)+n*(tau-r)*(U-root*V)**2) == 0
    return {'kind': kind, 'r': r, 'parameter': parameter, 'parameter_symbol': parameter_symbol,
            'root': root, 'parameters': parameters, 'tau': tau, 'weight': eps,
            'source_variables': (t, U, V), 'variables': template['variables'],
            'normalization_variable': v, 'inputs': inputs, 'old_kernel': template['old_kernel'],
            'constants': template['constants'], 'm': m, 'j': j, 'A_shifted': AA, 'E_shifted': EE,
            'F': F, 'H': H, 'K': K, 'B': B, 'ell': ell, 'quartics': quartics,
            'constraints': constraints, 'constraint_columns': columns, 'constraint_minor': constraint_minor,
            'frame_monomials': frame_monomials, 'frame_minor': frame_minor, 'excluded': excluded}


def verify():
    results = []
    for kind in ('node', 'cusp'):
        data = model(kind)
        results.append({'kind': kind, 'parameters': list(map(str, data['parameters'])),
                        'constraint_minor': str(data['constraint_minor']),
                        'input_frame_minor': str(data['frame_minor']),
                        'input_dimension': 5, 'original_constraints_F_H_quartics': 'PASS',
                        'residual_local_ideal': '(t-tau,(U/V-h)^2)',
                        'two_local_generators': 'b gives t-tau times a unit; e modulo b gives a nonzero unit times (U/V-h)^2'})
    return {'date': '2026-12-03', 'version': 1, 'results': results,
            'root_charts': 'h=0 and h=1; for h!=0 use the pencil-preserving U=h*U_new',
            'scope': 'The existing nodal (1,1) and cuspidal j=d=1 branches with finite distinct r,tau and finite repeated root; no tau=r or arbitrary proximity-direction claim.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    print('PASS: direct repeated-root H5, local cluster ideal, cubic and quartic identities.')


if __name__ == '__main__':
    main()
