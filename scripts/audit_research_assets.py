#!/usr/bin/env python3
"""Read-only source-use and syntactic-duplication audit; never a deletion list."""
from __future__ import annotations

import argparse
import ast
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re


SUFFIXES = {'.tex', '.py', '.json', '.md', '.txt', '.cpp', '.hpp', '.sh'}
SOURCE_DIRS = ('papers', 'sections', 'research', 'computations', 'scripts', 'tests', 'docs')
PY_REF = re.compile(r'(?<![\w.])([A-Za-z0-9_][A-Za-z0-9_.-]*\.py)(?![\w.])')


def audit(root, query='', limit=15):
    root = Path(root).resolve()
    files = sorted({p for d in SOURCE_DIRS for p in (root / d).rglob('*')
                    if p.is_file() and p.suffix in SUFFIXES
                    and not any(x.startswith('.') or x in {'build', '__pycache__'}
                                for x in p.relative_to(root).parts)}
                   | {p for p in root.glob('*.md') if p.is_file()})
    assets = sorted(p for p in files if p.suffix == '.py'
                    and p.relative_to(root).parts[0] in ('computations', 'scripts'))
    names = defaultdict(list)
    for p in assets:
        names[p.name].append(p.relative_to(root).as_posix())
    refs, imports, functions, bodies, parse_errors = (defaultdict(set), defaultdict(set),
                                                       defaultdict(list), defaultdict(list), [])
    for p in files:
        rel = p.relative_to(root).as_posix()
        text = p.read_text(encoding='utf-8')
        for name in set(PY_REF.findall(text.replace(r'\_', '_'))):
            for target in names.get(name, ()):
                if target != rel:
                    refs[target].add(rel)
        if p.suffix != '.py':
            continue
        try:
            tree = ast.parse(text, filename=rel)
        except SyntaxError as exc:
            parse_errors.append({'path': rel, 'line': exc.lineno, 'error': exc.msg})
            continue
        for node in ast.walk(tree):
            modules = ([a.name for a in node.names] if isinstance(node, ast.Import)
                       else [node.module] if isinstance(node, ast.ImportFrom) and node.module else [])
            for module in modules:
                for target in names.get(module.rsplit('.', 1)[-1] + '.py', ()):
                    if target != rel:
                        imports[target].add(rel)
        if p not in assets:
            continue
        def digest(node):
            return hashlib.sha256(ast.dump(node, include_attributes=False).encode()).hexdigest()
        bodies[digest(tree)].append(rel)
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                functions[digest(node)].append((rel, node.name))
    paths = [p.relative_to(root).as_posix() for p in assets]
    match = lambda s: query.casefold() in s.casefold()
    selected = [x for x in paths if match(x)]
    groups = lambda d: sorted((sorted(v) for v in d.values() if len(v) > 1
                              and any(match(str(x)) for x in v)), key=lambda v: (-len(v), v))
    same_bodies, same_functions = groups(bodies), groups(functions)
    rows = [{'path': x, 'literal_mentions': len(refs[x]), 'imports': len(imports[x]),
             'examples': sorted(refs[x] | imports[x])[:4]} for x in selected]
    rows.sort(key=lambda x: (-x['imports'], -x['literal_mentions'], x['path']))
    return {'scope': 'Static lexical/AST evidence only; no semantic equivalence or proof dependency certification. '
                     'Absent references never imply safe deletion. Dynamic imports and paths may be missed; '
                     'same AST function bodies can depend on different globals.',
            'files_read': len(files), 'python_assets': len(assets), 'matched_assets': len(selected),
            'ambiguous_basenames': sorted(k for k,v in names.items() if len(v)>1),
            'parse_errors': parse_errors[:limit], 'parse_error_count': len(parse_errors),
            'same_module_ast_groups': len(same_bodies), 'same_function_ast_groups': len(same_functions),
            'module_candidates': same_bodies[:limit], 'function_candidates': same_functions[:limit],
            'assets_with_no_detected_incoming_mention': sum(not refs[x] and not imports[x] for x in selected),
            'assets': rows[:limit], 'omitted_assets': max(0, len(rows)-limit)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--query', default='')
    p.add_argument('--limit', type=int, default=15)
    a = p.parse_args()
    if not 1 <= a.limit <= 100:
        p.error('--limit must be between 1 and 100')
    print(json.dumps(audit(a.root, a.query, a.limit), ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
