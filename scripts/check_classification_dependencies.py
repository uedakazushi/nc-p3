#!/usr/bin/env python3
"""Regression checks for the classification review queue and its source addresses."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from classification_dependencies import DEFAULT_ROOT, ROOTS, trace
from check_classification_replay import check
from replay_classification import jobs, review_plan
import replay_inputs


def check_binding():
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for p in ('computations', 'scripts', 'run'):
            (root / p).mkdir()
        for name in ('requirements.txt', 'requirements-symbolic.txt', 'scripts/helper.py',
                     'computations/trial.py', 'computations/data.json'):
            (root / name).write_text('initial')
        run = root / 'run'
        plan = {'trial': [['computations/trial.py']]}
        for name, data in [('plan.json', json.dumps(plan)), ('trial.json', '[0]'), ('trial.log', 'ok')]:
            (run / name).write_text(data)
        inputs = replay_inputs.begin(root, run)
        helper = root / 'scripts/helper.py'
        helper.write_text('changed')
        try:
            replay_inputs.finish(root, run, plan, inputs)
        except ValueError:
            pass
        else:
            raise AssertionError('mid-run input change accepted')
        helper.write_text('initial')
        replay_inputs.finish(root, run, plan, inputs)
        assert replay_inputs.compare(root, [run])['files'] == 5
        for p in (helper, root / 'computations/data.json', run / 'inputs.json',
                  run / 'plan.json', run / 'trial.log', run / 'trial.json'):
            old = p.read_text()
            p.write_text(old+' ')
            try:
                replay_inputs.compare(root, [run])
            except ValueError:
                pass
            else:
                raise AssertionError('source or output change accepted: '+str(p))
            p.write_text(old)


def check_logs():
    with TemporaryDirectory() as tmp:
        a, b = (Path(tmp)/v for v in ('original', 'corrected'))
        expected = {'example': [['test.py']]}
        for d in (a, b):
            d.mkdir()
            (d/'plan.json').write_text(json.dumps(expected))
            (d/'example.log').write_text('ok')
            (d/'example.json').write_text('[0]')
        (a/'example.json').write_text('[1]')
        result = check(expected, [a, b])
        assert result['superseded_failures'] == [{'group': 'example', 'exit_codes': [1]}]
        (b/'example.log').write_text('   ? Singular diagnostic')
        for dirs in ([], [a], [b]):
            try:
                check(expected, dirs)
            except ValueError:
                continue
            raise AssertionError('missing, failed or suspect run accepted')


def main():
    report, _, canonical = trace(DEFAULT_ROOT, ROOTS)
    nodes = report['nodes']
    assert not report['summary']['cycle']
    assert len(set(map(canonical, ROOTS))) == len(ROOTS)
    assert canonical('papers/nc-p3.tex:lem:intrinsic-elliptic-tau') == 'lem:intrinsic-elliptic-tau'
    file = 'sections/fixed_conic_completion.tex'
    bridge = 'lem:conic-quantum-bridge'
    conic = 'thm:fixed-conic-normal-form'
    assert canonical(file+':'+bridge) == bridge
    for address in (file+':thm:absent', 'sections/septic_transport.tex:'+bridge):
        assert canonical(address) == address
    group = file+':'+bridge+' and '+conic
    grouped, _, _ = trace(DEFAULT_ROOT, [file, group])
    assert {bridge, conic} <= set(grouped['nodes'][file]['locations'])
    assert set(grouped['nodes'][group]['locations']) == {bridge, conic}
    assert bridge in nodes[conic]['proof_refs']
    assert 'lem:bell-septic-coordinate' in nodes
    assert 'lem:intrinsic-finite-filter' in nodes
    for label in ('cor:global-graded-parameters', 'thm:finite-shift-anchors',
                  'lem:shift-no-eight', 'thm:graded-fiber-cardinality'):
        assert label in nodes
    fixed = 'cor:all-graded-image-seventeen-cover'
    comparison, _, _ = trace(DEFAULT_ROOT, ['GRADED-FILTER-COMPARISON'])
    assert fixed in comparison['nodes']
    assert not {fixed, 'research/BASELINE.md', 'thm:seventeen-distinct-as-components',
                'thm:scalar-minus-star-nonzero-walsh'} & nodes.keys()
    for name in report['script_mentions']:
        paths = [DEFAULT_ROOT / name, DEFAULT_ROOT / 'computations' / name]
        assert sum(p.is_file() for p in paths) == 1, name
        assert 'verify_external_' not in name, name
    # Named proofs must follow the statement even after intervening lemmas.
    for owner, reference in [
        ('thm:finite-generic-reduced', 'lem:long-site-uniform-corner'),
        ('thm:marked-opposite-eight', 'lem:ternary-net-commutator'),
        ('thm:polynomial-null-poisson', 'lem:intrinsic-poisson-cone'),
        ('lem:intrinsic-poisson-cone', 'lem:star-product-transverse'),
        ('lem:star-product-transverse', 'lem:polynomial-slice-artin'),
        ('thm:polynomial-poisson-slice', 'lem:star-product-transverse'),
        ('thm:positive-rank-recognition', 'thm:integral-quintic-automatic'),
        ('thm:positive-rank-recognition', 'cor:sextic-low-mark'),
        ('thm:positive-rank-recognition', 'thm:septic-linear-syzygy'),
        ('lem:finite-pair-direct', 'cor:finite-generic-axis'),
        ('lem:finite-pair-direct', 'prop:as-components-generic-points'),
        ('thm:finite-noncurvilinear-bound', 'cor:finite-tangent-direct'),
        ('cor:finite-tangent-direct', 'thm:finite-tangent-edge-direct'),
        ('cor:finite-tangent-direct', 'thm:fixed-mark-linear-completion'),
        ('thm:curve-contraction-intersection', 'thm:principal-trisecant'),
        ('prop:double-site-paired-lines', 'lem:scroll-small-support'),
        ('prop:long-site-jet', 'thm:principal-trisecant'),
        ('thm:two-mark-trisecant', 'thm:principal-trisecant'),
        ('thm:walsh-full-component', 'thm:full-fifteen-component'),
        ('thm:walsh-full-component', 'thm:rank-fifteen-covers'),
        ('thm:full-fifteen-component', 'thm:unrestricted-doublet'),
        ('thm:full-fifteen-component', 'cor:klein-four-configurations'),
        ('thm:two-mark-forced-line', 'cor:two-mark-seventeen-base'),
        ('thm:two-mark-delta-one', 'thm:two-mark-four-axes'),
        ('thm:two-mark-four-axes', 'prop:two-mark-ten-exact'),
        ('thm:two-mark-only-triangles', 'lem:two-mark-unipotent-factors'),
        ('thm:two-mark-two-trisecants', 'cor:two-mark-seventeen-base'),
        ('thm:two-mark-opposite-trisecants', 'prop:two-mark-neighbor-defect'),
        ('lem:two-mark-noncollinear-edge', 'prop:two-mark-two-scalar-directions'),
        ('prop:two-mark-two-scalar-directions', 'lem:two-mark-localized-edge'),
        ('thm:two-mark-line-triangle', 'prop:trisecant-interpolation'),
        ('cor:two-mark-triangle-parity', 'cor:finite-no-four-on-line'),
        ('cor:finite-generic-no-opposite-zero', 'prop:finite-same-mark-dimension'),
        ('prop:finite-same-mark-dimension', 'lem:ternary-tensor-ten'),
        ('cor:finite-generic-no-opposite-zero', 'prop:finite-pair-twist-bound'),
        ('prop:finite-pair-twist-bound', 'lem:five-common-edge-relations'),
        ('cor:finite-generic-axis', 'prop:finite-axis-differential'),
        ('thm:two-mark-one-zero', 'prop:two-mark-five-obstruction'),
        ('lem:two-mark-seven-types', 'prop:two-mark-five-obstruction'),
        ('prop:two-mark-five-obstruction', 'lem:two-mark-bracket-line'),
        ('thm:two-mark-unit-trace', 'lem:two-mark-unit-determinant'),
        ('thm:two-mark-unit-trace', 'prop:two-mark-unit-kernel'),
        ('thm:two-mark-nine', 'lem:two-mark-simple-column'),
        ('lem:two-mark-simple-column', 'prop:two-mark-column-pencil'),
        ('prop:two-mark-column-pencil', 'lem:two-mark-column-fixed'),
        ('prop:two-mark-column-pencil', 'lem:two-mark-pole'),
        ('lem:two-mark-localized-edge', 'prop:two-mark-edge-defect'),
        ('prop:two-mark-edge-defect', 'thm:two-mark-cross-ext'),
        ('lem:two-mark-overlap-neighbors', 'prop:two-mark-adjacent-constant'),
        ('thm:two-mark-walsh-only', 'lem:two-mark-seven-equations'),
        ('thm:two-mark-walsh-only', 'lem:two-mark-adjacent-recovery'),
        ('lem:two-mark-adjacent-recovery', 'prop:marked-completion-quartic-obstruction'),
        ('thm:twenty-point-distinct-companion', 'lem:normal-parameter-six-test'),
    ]:
        assert reference in nodes[owner]['proof_refs'], (owner, reference)
    assert 'computations/verify_twenty_point_companion.py' in nodes['thm:twenty-point-distinct-companion']['scripts']
    assert 'thm:quotient-socle-recognition' in nodes['cor:finite-walsh-socle']['proof_refs']
    assert 'thm:equal-normal-moment' in nodes['cor:finite-walsh-twelve']['proof_refs']
    assert not {'thm:polynomial-poisson-slice', 'lem:intrinsic-poisson-cone'} & set(nodes['lem:star-product-transverse']['proof_refs'])
    assert 'thm:singular-integral-quintic-exclusion' not in nodes['thm:positive-rank-recognition']['proof_refs']
    ctx = report['context']
    assert 'thm:rank-fifteen-all-ordinary' in ctx['statement_refs']
    assert 'thm:nonfinite-double-saturation' not in ctx['statement_refs']
    assert 'thm:rank-fourteen-center' in nodes and 'thm:plane-edge-resultant' in nodes
    assert 'thm:finite-walsh-thirty-five' in nodes
    assert 'LiuWangWuOre' in ctx['literature']
    assert 'cor:two-mark-overlap-total' not in nodes['thm:two-mark-walsh-only']['proof_refs']
    fibres = 'thm:two-mark-overlap-fibres'
    bounds, _, _ = trace(DEFAULT_ROOT, ['cor:two-mark-overlap-total', 'cor:two-mark-xy-exact'])
    for label in ('cor:two-mark-overlap-total', 'cor:two-mark-xy-exact'):
        assert fibres in bounds['nodes'][label]['proof_refs']
    assert 'lem:two-mark-overlap-rank' in bounds['nodes'][fibres]['proof_refs']
    primary = jobs(report)
    extended = review_plan(ROOTS, extended=True)
    assert {'verify_scalar_quarter_witness', 'verify_bell_eighth_intrinsic'} <= set(extended)
    assert 'verify_trisecant_common_quadric_locus' in extended
    assert 'verify_vertical_cubics' in extended
    assert 'verify_reflection_integral_lines' in extended
    assert 'verify_reflection_product_degree' in extended
    assert 'verify_finite_ternary_twists' in extended
    assert 'verify_two_ext_pairs' in extended
    assert 'verify_three_ext_pairs' in extended
    assert 'verify_two_mark_cross_ext' in extended
    assert 'verify_two_mark_overlap' in extended
    assert 'verify_trisecant_growth' in extended
    assert 'verify_quintic_failure_divisors' in extended
    assert 'verify_trisecant_walsh_divisor' in extended
    assert 'verify_finite_axis_boundary' in extended
    assert 'verify_axis_quartic_pencil' in extended
    assert 'verify_finite_axis_forms' in extended
    assert 'verify_unconditional_edge_finiteness' in extended
    assert 'verify_balanced_quarter_witness' in extended
    assert 'verify_negative_shift_planes' in extended
    assert 'verify_septic_nakayama' in extended
    assert 'verify_triple_fourth' in extended
    assert 'verify_fourth_simple_intrinsic' in extended
    assert 'verify_quarter_triples' in extended
    assert 'verify_primitive_quarter' in extended
    assert {'verify_shift_tori', 'verify_shift_fourth_order'} <= extended.keys()
    assert {'verify_terminal_spectra', 'verify_intrinsic_eighth_pencil',
            'verify_nakayama_support_bound', 'verify_order_sixteen_support'} <= extended.keys()
    assert not any(name.startswith('verify_external_') for name in extended)
    assert {'verify_walsh_symmetric_windows', 'verify_rank_fourteen_center'} <= primary.keys()
    assert {'verify_conductor_pencil', 'verify_finite_planar_window_orbits',
            'verify_rank_fifteen_all_ordinary'} <= extended.keys() - primary.keys()
    assert not {'pbw_complex', 'rank_fourteen_function_field',
                'rank_fifteen_signed_curve_field', 'finite_rank_recognition', 'edge_shift_rank', 'marked_edge_completion', 'reflection_edge_rank'} & extended.keys()
    assert {'verify_rank_fifteen_covers', 'verify_walsh_full_component',
            'verify_klein_full_rank_configurations', 'verify_unrestricted_doublet_deformations',
            'verify_twenty_conormal_identities'} <= primary.keys()
    assert {'verify_balanced_edge_pencil', 'verify_common_tangent_octad',
            'verify_finite_connected_regularity', 'verify_finite_high_order_half_turn',
            'verify_septic_twist_classes',
            'verify_third_rectangle_frames', 'verify_rank_fifteen_oriented_eighth_cut',
            'verify_klein_polystable_limits'} <= extended.keys() - primary.keys()
    # At a double site the proof cites the length equation. Its theorem owner is
    # checked in manuscript-links, and the result index names that theorem.
    assert 'thm:principal-trisecant' in nodes['prop:double-site-paired-lines']['declared']
    # Also check the full coordinates route, including the intersection with Q_30.
    coordinates, _, _ = trace(DEFAULT_ROOT, ['thm:class-coordinates'])
    current = coordinates['nodes']
    determinants = current['lem:negative-character-determinants']
    assert not coordinates['summary']['cycle']
    for field in ('declared', 'proof_refs'):
        assert {'thm:full-fifteen-component', 'thm:walsh-full-component'} <= set(determinants[field])
    assert not {'thm:finite-nineteen-excluded', 'thm:finite-generic-edge-stabilizer',
                'thm:tangent-edge-forty-three'} & current.keys()
    check_binding()
    check_logs()
    print('PASS: eight roots, comparison, contextual checks, script paths and replay records.')
    print('No inference about unstated dependencies or validity of proofs.')


if __name__ == '__main__':
    main()
