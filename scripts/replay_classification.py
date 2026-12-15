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
    for module in ('marked_edge_completion', 'reflection_edge_rank', 'edge_shift_rank', 'finite_cofactor_pencil', 'finite_edge_stability', 'finite_rank_recognition', 'pbw_complex', 'rank_fourteen_function_field', 'rank_fifteen_signed_curve_field'):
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, help='create a fresh directory for logs and reports')
    parser.add_argument('--only', action='append', help='select one group by name, repeatable')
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
    groups = review_plan(args.roots or ROOTS, args.extended)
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
        results = list(pool.map(run, sorted(groups)))
    if args.bind_sources:
        replay_inputs.finish(ROOT, directory, groups, before)
    print('Groups with zero exit status:', sum(results), '/', len(results))
    sys.exit(not all(results))


if __name__ == '__main__':
    main()
