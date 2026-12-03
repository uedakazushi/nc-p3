#!/usr/bin/env python3
"""Uniform original quartic lower bounds on finite cuspidal line strata.

The normalized residual quadratic q0=s^2-M*s+N and the joint quadratic
J=s^2-(u-w)*s-v share one root on the first chart and coincide on the
second. All coefficients lie in integral parameter rings with only tau
and tau-1 inverted. Exact generic ranks specialize to uniform LOWER
bounds, even if the chosen generic polynomial kernel frame collapses.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import sympy as s

import cubic_cone_genus_two_cusp_finite_nonscalar as source
from cubic_cone_genus_two_flint_kernel import polynomial_kernel_flint


def verify(branch, verbose=True):
    tau, u, v, m, n = source.tau, source.u, source.v, source.m, source.n
    M, z, X = s.symbols('M z X')
    w = 1-1/tau-u
    delta = u-w
    if branch == 'line':
        substitution = {m:tau**2*M, n:tau**4*z*(M-z), v:z**2-delta*z}
        expected = 7
        q0 = X**2-M*X+z*(M-z)
        J = X**2-delta*X-(z**2-delta*z)
        assert s.expand(q0.subs(X, z)) == 0
        assert s.expand(J.subs(X, z)) == 0
    elif branch == 'two_lines':
        substitution = {m:tau**2*delta, n:-tau**4*v}
        expected = 9
        q0 = X**2-m*X/tau**2+n/tau**4
        J = X**2-delta*X-v
        assert s.cancel(q0.subs(substitution, simultaneous=True)-J) == 0
    else:
        raise ValueError(branch)
    data = source.model()
    data['inputs'] = [s.factor(f.subs(substitution, simultaneous=True))
                      for f in data['inputs']]
    data['parameters'] = tuple(sorted(
        set().union(*(f.free_symbols for f in data['inputs']))
        - set(data['source_variables']), key=s.default_sort_key))
    operator, _, denominator, _ = source.relation_operator(data, 4, with_kernel=False)
    assert operator.shape == (97, 70)
    assert source.unit_on_chart(denominator)
    certificate = {}
    rows, _ = polynomial_kernel_flint(operator, data['parameters'],
        certificate=certificate, verbose=verbose,
        name='cusp finite '+branch+' quartics', native=True)
    assert len(rows) == expected and certificate['rank'] == 70-expected
    assert certificate['original_operator_kernel_verified']
    return dict(branch=branch, parameters=list(map(str, data['parameters'])),
        substitution={str(k):str(v) for k, v in substitution.items()},
        inverted_factors=['tau', 'tau-1'], operator_shape=[97, 70],
        cleared_operator_denominator=str(s.factor(denominator)),
        exact_generic_rank=70-expected, uniform_quartic_lower_bound=expected,
        generic_original_kernel_identities_checked=True,
        proof_of_uniformity='all larger minors vanish over an integral parameter ring',
        zero_roots_repeated_roots_and_m_zero_retained=True,
        special_fibre_frame_independence_asserted=False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--branch', choices=['line', 'two_lines', 'both'], default='both')
    parser.add_argument('--quiet', action='store_true')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    branches = ['line', 'two_lines'] if args.branch == 'both' else [args.branch]
    results = [verify(branch, not args.quiet) for branch in branches]
    print('PASS finite cusp line strata: uniform quartic lower bounds',
          [(item['branch'], item['uniform_quartic_lower_bound']) for item in results], flush=True)
    if args.json:
        args.json.write_text(json.dumps(dict(date='2026-12-03', version=1,
            arithmetic='exact QQ polynomial operators; python-flint; no cache',
            results=results), ensure_ascii=False, indent=2)+'\n')
