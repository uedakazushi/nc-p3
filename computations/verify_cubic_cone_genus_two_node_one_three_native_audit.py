#!/usr/bin/env python3
"""Re-run original nodal (1,3) assertions with independent native elimination.

2026-12-03 / v1. All original constructors, pivot lists, unit tests and
support identities remain unchanged. Only the elimination implementation
is selected in this audit process; no stable verifier module is edited.
No cached matrix, kernel or numerical sample replaces an identity check.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint
import verify_cubic_cone_genus_two_node_one_three_linear_relations as linear
import verify_cubic_cone_genus_two_node_one_three_quadratic_relations as quadratic


def verify(support='none'):
    # Change only this process's backend. The source modules keep their API.
    linear.prescribed_kernel = prescribed_kernel_flint
    quadratic.prescribed_kernel = prescribed_kernel_flint
    result = dict(backend='independent native flint with prescribed original pivots',
                  linear=linear.verify(), quadratic=quadratic.verify())
    if support in ('chain', 'both', 'all'):
        import verify_cubic_cone_genus_two_node_one_three_chain_support as chain
        result['chain_support'] = chain.verify()
    if support in ('separate', 'both', 'all'):
        import verify_cubic_cone_genus_two_node_one_three_separate_nontriangular as separate
        result['separate_nontriangular_support'] = separate.verify()
    if support in ('triangular', 'all'):
        import verify_cubic_cone_genus_two_node_one_three_separate_triangular_support as triangular
        result['separate_triangular_support'] = triangular.verify()
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--support', choices=('none', 'chain', 'separate', 'both', 'triangular', 'all'),
                        default='none', help='both: chain and nontriangular separate; all: also triangular separate')
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    result = verify(args.support)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
