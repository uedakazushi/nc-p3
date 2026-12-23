#!/usr/bin/env python3
"""Offline structural checks, including local TeX inputs; not a proof or compile."""
from pathlib import Path
import json
import re
import sys
from research_index import ResearchIndex

ROOT = Path(__file__).resolve().parents[1]
REQUIRED = [
    'README.md', 'AGENTS.md', 'START_CODEX_ja.md', 'papers/nc-p3.tex',
    'lean/README.md', 'lean/lean-toolchain', 'lean/lakefile.toml', 'lean/lake-manifest.json',
    'lean/FourWindow/Proportionality.lean', 'lean/FourWindow.lean', 'lean/Audit.lean',
    'sections/elliptic_ore_family.tex', 'sections/ore_complete.tex',
    'sections/isogeny_invariant.tex', 'sections/nonore_family.tex',
    'sections/nonore_period_two.tex',
    'sections/ore_boundary.tex', 'sections/nine_closure.tex', 'sections/four_window.tex',
    'sections/local_moduli.tex', 'sections/algebraic_family.tex', 'sections/frobenius_tensor.tex', 'sections/quantum_indexed.tex', 'sections/polynomial_ore.tex', 'sections/anticommutative_ore.tex', 'sections/quantum_ore.tex', 'sections/clifford_rank_slice.tex',
    'computations/frobenius_tensor.py', 'computations/verify_frobenius_tensor.py',
    'computations/verify_quantum_tensor_rank.py', 'computations/verify_symmetric_congruence.py', 'computations/tensor_symmetrization.py', 'computations/verify_rank_two_exclusion.py', 'computations/verify_quantum_indexed.py', 'computations/verify_polynomial_ore.py',
    'research/polynomial_ore_certificate.json',
    'computations/verify_indexed_polynomial_ore.py',
    'computations/verify_indexed_anticommutative_ore.py',
    'research/indexed_polynomial_ore_certificate.json',
    'research/indexed_anticommutative_ore_certificate.json',
    'computations/verify_quantum_ore.py', 'research/quantum_ore_certificate.json',
    'computations/verify_clifford_rank_slice.py', 'research/clifford_rank_slice_certificate.json',
    'computations/verify_symmetric_specialization.py', 'research/symmetric_specialization_certificate.json',
    'computations/verify_singular_symmetrizer_boundary.py', 'research/singular_symmetrizer_boundary_certificate.json',
    'computations/verify_permutation_support_limits.py', 'research/permutation_support_limits_certificate.json',
    'sections/product_net_boundary.tex', 'computations/product_net_boundary.py',
    'computations/verify_product_net_dominance.py', 'computations/verify_product_net_homology.py',
    'research/product_net_dominance_certificate.json',
    'sections/reduced_quadric_boundary.tex', 'computations/verify_reduced_octad_frame.py',
    'research/reduced_octad_frame_certificate.json', 'research/boolean_quadric_homology_certificate.json',
    'sections/boolean_quadric_boundary.tex', 'computations/boolean_quadric_frame.py',
    'computations/quintic_field_analysis.py', 'computations/verify_boolean_quadric_frame.py',
    'computations/verify_boolean_quadric_homology.py', 'research/boolean_quadric_frame_certificate.json',
    'computations/flint_rational_function.py', 'computations/verify_generic_one_point_boundary.py',
    'research/generic_one_point_boundary_certificate.json', 'requirements-symbolic.txt',
    'sections/truncated_quadric_boundary.tex', 'computations/generic_boundary_field.py',
    'computations/verify_truncated_quadric_boundary.py', 'research/truncated_quadric_boundary_certificate.json',
    'sections/nonkoszul_boundary.tex', 'computations/verify_nonkoszul_boundary.py',
    'research/nonkoszul_boundary_certificate.json',
    'computations/verify_ci_centroid.py', 'research/ci_centroid_certificate.json',
    'computations/verify_pure_anticommutative_slice.py',
    'research/pure_anticommutative_slice_certificate.json', 'research/frobenius_tensor_certificate.json',
    'research/classification_branches.json', 'research/plan_ja.tex',
    'research/notes_ja.tex', 'research/BASELINE.md', 'research/STATE.json',
    'research/validation.json', 'research/moduli_certificate.json',
    'research/algebraic_family_certificate.json',
    'research/elliptic_family_certificate.json', 'research/ore_derivation_certificate.json',
    'research/isogeny_certificate.json', 'research/nonore_certificate.json',
    'research/nonore_point_certificate.json',
    'research/ore_boundary_certificate.json', 'research/nine_closure_certificate.json', '.latexmkrc', '.gitignore',
    '.vscode/settings.json', '.vscode/extensions.json', 'requirements.txt', 'computations/pbw_complex.py',
    'computations/verify_moduli_jets.py', 'computations/verify_exterior_trace.py',
    'computations/verify_period_witness.py', 'computations/verify_third_order_samples.py',
    'computations/verify_algebraic_family.py', 'computations/verify_elliptic_family.py', 'computations/verify_ore_derivations.py',
    'computations/verify_isogeny_invariant.py', 'computations/verify_nonore_family.py',
    'computations/verify_nonore_point_geometry.py',
    'computations/verify_ore_boundary.py', 'computations/verify_nine_closure_tangent.py',
]
errors = []
for name in REQUIRED:
    if not (ROOT / name).is_file():
        errors.append('missing ' + name)


def expanded_tex(name, ancestors=(), main_directory=None):
    """Expand local inputs from the main document directory, as latexmk -cd does."""
    path = (ROOT / name).resolve()
    if not path.is_relative_to(ROOT) or path in ancestors:
        errors.append('invalid or cyclic TeX input ' + name)
        return ''
    if not path.is_file():
        errors.append('missing TeX input ' + name)
        return ''
    if main_directory is None:
        main_directory = path.parent
    text = path.read_text(encoding='utf-8')
    clean = '\n'.join(re.split(r'(?<!\\)%', line, maxsplit=1)[0]
                      for line in text.splitlines())
    if re.search(r'^[ \t]*(?:input|include)\s*\{', clean, re.M):
        errors.append('missing backslash on TeX input in ' + name)

    def replace(match):
        child = match.group(1)
        if not child.endswith('.tex'):
            child += '.tex'
        child_path = (main_directory / child).resolve()
        if not child_path.is_relative_to(ROOT):
            errors.append('TeX input outside repository ' + child)
            return ''
        return expanded_tex(str(child_path.relative_to(ROOT)),
                            ancestors + (path,), main_directory)
    return re.sub(r'\\(?:input|include)\{([^}]+)\}', replace, clean)


try:
    registry = ResearchIndex(ROOT)
    registry.validate()
    state = registry.materialize_state()
    for path in state['document_paths'].values():
        if not (ROOT / path).is_file():
            errors.append('broken document path ' + path)
    ids = [item['id'] for item in state['tasks']]
    if len(ids) != len(set(ids)):
        errors.append('duplicate task id')
    if state['next_task_id'] not in ids:
        errors.append('next task not present')
    for path in ROOT.rglob('*.json'):
        # Lake dependencies include third-party JSONC. Still check lean/lake-manifest.json.
        if 'build' not in path.parts and not path.is_relative_to(ROOT / 'lean/.lake'):
            json.loads(path.read_text(encoding='utf-8'))
except (OSError, ValueError, KeyError) as exc:
    errors.append('JSON/state validation: ' + str(exc))
    state = {}

paper_labels = set()
for name in ['papers/nc-p3.tex', 'research/plan_ja.tex', 'research/notes_ja.tex']:
    clean = expanded_tex(name)
    depth = 0
    for char in re.findall(r'(?<!\\)[{}]', clean):
        depth += 1 if char == '{' else -1
        if depth < 0:
            errors.append('closing brace without open ' + name)
            depth = 0
    if depth:
        errors.append('unbalanced braces ' + name)
    stack = []
    for op, env in re.findall(r'\\(begin|end)\{([^}]+)\}', clean):
        if op == 'begin':
            stack.append(env)
        elif not stack or stack.pop() != env:
            errors.append('environment mismatch ' + name)
    if stack:
        errors.append('unclosed environment ' + name)
    labels = re.findall(r'\\label\{([^}]+)\}', clean)
    if len(labels) != len(set(labels)):
        errors.append('duplicate label ' + name)
    for key in re.findall(r'\\(?:eqref|ref)\{([^}]+)\}', clean):
        if key not in labels:
            errors.append('unresolved ref ' + name + ':' + key)
    bibliography = set(re.findall(r'\\bibitem\{([^}]+)\}', clean))
    for entry in re.findall(r'\\cite(?:\[[^]]*\])?\{([^}]+)\}', clean):
        for key in entry.split(','):
            if key.strip() not in bibliography:
                errors.append('unresolved citation ' + name + ':' + key)
    if name == 'papers/nc-p3.tex':
        paper_labels = set(labels)
for result in state.get('mathematical_results', []):
    proof = result.get('proof', '')
    if proof.startswith('papers/nc-p3.tex:') and proof.split(':', 1)[1] not in paper_labels:
        errors.append('broken proof reference ' + result['id'])
if (ROOT / '.github/workflows').exists():
    errors.append('GitHub Actions forbidden')
if errors:
    print('\n'.join('FAIL: ' + error for error in errors))
    sys.exit(1)
print('PASS: current paths, JSON, tasks, expanded TeX inputs, labels and citations.')
print('NOTE: this is not a compile, formal proof, or higher-order obstruction check.')
