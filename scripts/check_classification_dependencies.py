#!/usr/bin/env python3
"""Regression checks for the classification review queue and its source addresses."""
from classification_dependencies import DEFAULT_ROOT, ROOTS, trace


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
    print('PASS: eight roots, comparison, labels, grouped proofs and script paths.')
    print('No inference about unstated dependencies or validity of proofs.')


if __name__ == '__main__':
    main()
