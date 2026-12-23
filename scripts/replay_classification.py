#!/usr/bin/env python3
"""Run the scripts in the classification review queue. Exit status is not proof review."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import replay_inputs

from classification_dependencies import DEFAULT_ROOT as ROOT, ROOTS, trace

SUPPLEMENTS = (
    # Independent checks retained outside the direct finite-edge and Walsh proofs.
    'thm:tangent-edge-forty-three', 'thm:finite-generic-edge-stabilizer',
    'cor:scalar-aut-unique-graded-fiber',
    "cor:raw-tensor-recognition", "cor:finite-cubic-six",
    'cor:reflection-nonplanar-third', 'thm:reflection-ribbon-three',
    'thm:reflection-dihedral-scheme', 'cor:reflection-polygon-quartic',
    'thm:reflection-polygon-vertical', 'thm:reflection-additive-vertical',
    'thm:reflection-polygon-third',
    'cor:reflection-product-gcd', 'thm:reflection-product-lines', 'thm:reflection-product-gluing',
    'cor:finite-pointwise-opposite-support', 'cor:finite-simple-pair-reflection',
    'prop:two-ext-fibers',
    'thm:three-ext-graded', 'cor:three-ext-no-walsh',
    'thm:two-mark-ext-three', 'prop:three-ext-period-one', 'cor:three-ext-orbits',
    'thm:two-mark-ext-matching', 'thm:two-mark-cross-inverse', 'cor:two-mark-edge-relations',
    'cor:two-mark-overlap-total', 'cor:two-mark-xy-exact',
    'cor:trisecant-homology-rate', 'thm:trisecant-growth', 'cor:axis-polynomial-growth', 'thm:trisecant-center-growth',
    'cor:trisecant-cofactor-degree', 'thm:quintic-failure-crossing', 'thm:axis-trisecant-cover',
    'thm:trisecant-walsh-divisor',
    'cor:axis-failure-three', 'thm:single-axis-all-ambient', 'thm:reflection-form-pairs',
    'prop:axis-quartic-pencil', 'thm:finite-axis-forms',
    'cor:opposite-edge-finiteness',
    'thm:optimal-period-one-spectra', 'thm:optimal-spectra',
    'thm:balanced-quarter-witness',
    'cor:order-two-spectra-sharp', 'thm:negative-plane-torus-lifts', 'thm:smooth-quadric-shifts',
    'cor:septic-required-spectra',
    'thm:triple-fourth-lifts',
    'thm:fourth-simple-intrinsic',
    'cor:fourteen-spectra', 'thm:quarter-triple-conic',
    'cor:fifteen-spectra', 'cor:fifteenth-conjugate-open-orbit-component',
    'thm:seven-positive-rank', 'prop:shift-torus-sharp', 'cor:shift-torus-minimum',
    'thm:twenty-one-spectra', 'prop:terminal-power-orbits',
    'thm:maximal-tangent-complete', 'thm:maximal-tangent-global-components',
    'thm:finite-symmetric-component-separation',  # special symmetric points
    'thm:singular-sextic-normalization',  # alternative proof for degree six
    'SEPTIC-TWIST-CLASSES', 'QUANTUM-TWIST-DISTANCES', 'ODD-TWIST-CONNECTED',
    'NONFINITE-RESIDUAL-UNIT', 'WALSH-EXCEPTION-FIXED-CUT', 'cor:finite-walsh-twelve',
    'thm:direct-generic-nakayama', 'cor:middle-normal-six',
    'thm:one-slot-sixteen', 'thm:finite-stabilizer-9600',
    'cor:two-edge-sixty-two', 'cor:edge-24-specialization', 'thm:sk-four-converse', 'thm:sk-four-stable-quotient', 'cor:sk-four-two-cusps', 'thm:quantum-square-scheme', 'thm:quantum-normal-length', 'thm:ore-projective-conductor', 'cor:ore-projective-curve-lengths',
    'prop:central-pbw-support-one-hzero-boundary-as',
    'thm:fourfold-line-all-as-lifts-period-one', 'thm:edge-determinant-differential',
    'thm:two-edge-cycle-obstruction', 'thm:edge-minor-eight',
    'thm:pullback-common-singularities', 'thm:pullback-ternary-restriction',
    'thm:septic-cone-orbits', 'thm:sixfold-scheme', 'thm:pullback-nilpotents',
    'thm:plane-mark-length', 'thm:plane-mark-pair',
    'thm:quintic-central-diagonal', 'thm:quintic-overlap-cubic',
    'cor:finite-binary-descent',
    'cor:elliptic-quintic-stable', 'cor:global-norm-recognition',
    'cor:walsh-mark-shift', 'thm:elliptic-quintic-center-curve', 'cor:walsh-thin-sharp',
    'cor:fixed-flat-strata', 'thm:fixed-five-relative-closed',
    'thm:fixed-five-smooth', 'prop:fixed-five-surface-closures', 'thm:fixed-eight-components',
    'cor:all-fixed-lengths', 'thm:fixed-five-specializations',
    'thm:fixed-five-only-q', 'thm:fixed-five-unmarked',
    'thm:fixed-five-all', 'thm:no-fixed-six-curve', 'thm:fixed-five-example',
    'cor:planar-finite-components', 'thm:planar-six-fixed', 'thm:septic-fixed-line',
    'thm:edge-neighbor-involution', 'thm:universal-edge-extension', 'thm:universal-edge-torsor', 'cor:universal-edge-components',
    'cor:universal-edge-fibers', 'cor:universal-edge-determinant', 'thm:edge-fixed-minors',
    'thm:spatial-single-edge', 'thm:spatial-pair-data', 'thm:spatial-binary-cubics', 'thm:spatial-triangle',
)

SUPPORT = 'verify_central_pbw_support_one_obstructions'
QUARTIC = 'verify_central_pbw_support_one_quartic_obstruction'
HELPER = 'quartic_plane_test'
FIXTURE = 'verify_one_return_involution'
MARKED = 'check_marked_completion_frobenius'


# These are citations of pinned external sources in hesse_image_component.tex.
# Never guess a local command from the basename of an external citation.
EXTERNAL_AS4 = frozenset({
    'code/verify_moduli_primitive_cyclic_contraction.py',
    'code/verify_moduli_primitive_length_two.py',
    'code/verify_moduli_quarter_first_component.py',
})


def jobs(report):
    paths = {}
    for name in report['script_mentions']:
        if name in EXTERNAL_AS4:
            if name not in (ROOT/'research/BASELINE.md').read_text():
                raise ValueError('unregistered external input: '+name)
            print('External as4 reference, not executed: '+name, file=sys.stderr)
            continue
        candidates = [p for p in (ROOT/name, ROOT/'computations'/name) if p.is_file()]
        if len(candidates) != 1:
            raise ValueError(name)
        path = candidates[0].relative_to(ROOT)
        if paths.setdefault(path.stem, str(path)) != str(path):
            raise ValueError(f'ambiguous basename: {name}')
    for module in ('general_cut_tor', 'marked_edge_completion', 'reflection_edge_rank', 'edge_shift_rank', 'finite_cofactor_pencil', 'finite_edge_stability', 'finite_rank_recognition', 'pbw_complex', 'rank_fourteen_function_field', 'rank_fifteen_signed_curve_field'):
        if module in paths:
            if not any(('from '+module+' import ') in (ROOT/p).read_text()
                       for k, p in paths.items() if k != module):
                raise ValueError('missing caller of '+module)
            del paths[module]
    if HELPER in paths:
        # This module only defines plane_check. Its callers do the assertions.
        if not any('from quartic_plane_test import plane_check' in (ROOT/p).read_text()
                   for p in paths.values()):
            raise ValueError('missing plane_check caller')
        del paths[HELPER]
    groups = {k: [[p]] for k, p in paths.items()}
    if QUARTIC in paths:
        # The quartic uses the ordered basis from this specific computation.
        producer = 'computations/'+SUPPORT+'.py'
        groups.pop(SUPPORT, None)
        groups[QUARTIC] = [[producer, '--output', 'CERT'], [paths[QUARTIC], '--certificate', 'CERT']]
    if FIXTURE in paths:
        groups[FIXTURE].append([paths[FIXTURE], '--fixture', 'generic'])
    if MARKED in paths:
        groups[MARKED][0] += ['--source', '--quintic']
    return groups


def review_plan(seeds, extended=False):
    report, _, _ = trace(ROOT, seeds)
    if report['summary']['cycle']:
        raise ValueError('cycle in dependencies')
    primary = jobs(report)
    if not extended:
        return primary
    extra = SUPPLEMENTS if tuple(seeds) == ROOTS else ()
    more, _, _ = trace(ROOT, [*seeds, *extra], include_statements=True)
    ctx = more['context']
    if more['summary']['cycle']:
        raise ValueError('cycle in supplementary dependencies')
    more['script_mentions'] = sorted(set(more['script_mentions']) |
                                     set(ctx.get('block_scripts', {})) |
                                     set(ctx.get('section_scripts', {})))
    combined = jobs(more)
    if any(combined.get(k) != v for k, v in primary.items()):
        raise ValueError('extended plan changes an original command')
    return combined


# Fixed repeatable queue for the changes since the bound c6aec8ba run.
# Includes callers and supplementary checks. This is a snapshot, not a
# claim that static imports detect every possible dependency.
REFRESH_GROUPS = '''
verify_axis_quartic_pencil verify_binary_conic
verify_conic_contact verify_curve_cofactor
verify_curvilinear_order_four verify_double_site_blocks
verify_double_site_commuting verify_double_site_cubic_fiber
verify_double_site_cycle verify_double_site_four_lines
verify_double_site_incidence verify_double_site_last_edges
verify_double_site_low_spectrum verify_double_site_sextic_curve
verify_double_site_sextics verify_double_site_singular_section
verify_double_site_symmetric verify_double_site_triple
verify_edge_klein_determinant verify_edge_linear_centers
verify_edge_septic_contact verify_edge_shift_rank
verify_edge_surface_twelve verify_edge_syzygy_ranks
verify_edge_weight_fan verify_finite_axis_boundary
verify_finite_axis_forms verify_finite_cofactor_pencil
verify_finite_edge_residue verify_finite_edge_stability
verify_finite_eight_involution verify_finite_middle_pairing
verify_finite_multiplier_forms verify_finite_opposite_multiplicities
verify_finite_rank_recognition verify_finite_trisecant_trace
verify_higher_incidence verify_long_site_corner
verify_long_site_minus verify_long_site_osculation
verify_long_site_polar verify_long_site_ratio
verify_long_site_return verify_long_site_sides
verify_long_site_square verify_long_site_uniform
verify_marked_edge_completion verify_middle_cut
verify_negative_fixed_curves verify_nine_colored_neighbors
verify_nine_extension_graphs verify_nodal_quartic_orbits
verify_nodal_walsh verify_one_slot_extension
verify_period_one_cycle verify_planar_incident_lines
verify_plane_triple_coefficients verify_positive_rank_recognition
verify_primitive_shift_limits verify_pure_planar_graphs
verify_quadric_divisor_order verify_quadric_graph_shifts
verify_quintic_failure_divisors verify_reflection_anticanonical
verify_reflection_edge_rank verify_scalar_quarter_witness
verify_sextic_cross_ratios verify_sextic_line_overlap
verify_sextic_nonreduced verify_six_secant_component
verify_swapped_skew_blocks verify_three_ext_pairs
verify_triple_shift_normal verify_trisecant_growth
verify_trisecant_interpolation verify_two_edge_determinants
verify_two_ext_pairs verify_two_mark_four_trisecants
verify_two_mark_trisecant verify_two_square_projection
verify_unconditional_edge_finiteness verify_unscaled_mark_minor
verify_walsh_divisor_shifts verify_walsh_transverse
'''.split()


def refresh_plan():
    if len(set(REFRESH_GROUPS)) != len(REFRESH_GROUPS):
        raise ValueError('duplicate refresh group')
    return jobs({'script_mentions': ['computations/'+k+'.py' for k in REFRESH_GROUPS]})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, help='create a fresh directory for logs and reports')
    parser.add_argument('--only', action='append', help='select one group by name, repeatable')
    parser.add_argument('--refresh', action='store_true',
                        help='use the fixed post-c6aec8ba verification queue instead of tracing roots')
    parser.add_argument('--extended', action='store_true', help='follow statement references recursively and include block scripts')
    parser.add_argument('--bind-sources', action='store_true',
                        help='compare local calculation inputs before and after the run')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('roots', nargs='*', help='default: all eight review roots')
    args = parser.parse_args()
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        parser.error('enable Python assertions')
    if args.bind_sources:
        if args.run is None:
            parser.error('--bind-sources requires --run')
        for tree in ('computations', 'scripts'):
            if (ROOT / tree) in (args.run.resolve(), *args.run.resolve().parents):
                parser.error('keep the output directory outside the input trees')
    if args.refresh and (args.roots or args.extended):
        parser.error('--refresh cannot be combined with --extended or named roots')
    groups = refresh_plan() if args.refresh else review_plan(args.roots or ROOTS, args.extended)
    if args.only:
        missing = sorted(set(args.only)-groups.keys())
        if missing:
            parser.error(f'unknown groups: {missing}')
        groups = {k: groups[k] for k in args.only}
    plan = json.dumps(groups, sort_keys=True, indent=2) + '\n'
    if args.run is None:
        print(plan, end='')
        return
    directory = args.run.resolve()
    directory.mkdir()
    if args.bind_sources:
        before = replay_inputs.begin(ROOT, directory)
    (directory/'plan.json').write_text(plan)
    print(len(groups), 'groups', sum(map(len, groups.values())), 'commands',
          sha256(plan.encode()).hexdigest(), flush=True)

    def run(k):
        log = directory / (k+'.log')
        start = time.monotonic()
        statuses = []
        with tempfile.TemporaryDirectory() as tmp, log.open('wb') as out:
            for cmd in groups[k]:
                argv = [str(Path(tmp)/'basis.json') if a == 'CERT' else a for a in cmd]
                result = subprocess.run([sys.executable]+argv, cwd=ROOT, stdout=out,
                                        stderr=subprocess.STDOUT,
                                        env=dict(os.environ, PYTHONHASHSEED='0'))
                statuses.append(result.returncode)
                if result.returncode:
                    break
        (directory/(k+'.json')).write_text(json.dumps(statuses)+'\n')
        print(k, statuses, round(time.monotonic()-start, 1), flush=True)
        return statuses == [0]*len(groups[k])

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        order = sorted(groups)
        if args.refresh:
            order.sort(key=lambda k: k not in ('verify_long_site_ratio', 'verify_long_site_minus'))
        results = list(pool.map(run, order))
    if args.bind_sources:
        replay_inputs.finish(ROOT, directory, groups, before)
    print('Groups with zero exit status:', sum(results), '/', len(results))
    sys.exit(not all(results))


if __name__ == '__main__':
    main()
