#!/usr/bin/env python3
"""Trace declared result dependencies and explicit TeX references inside proofs.

This is a reproducible review queue, not logical inference. In particular a reference
to part of a proof can pull in its other conclusions. An implicit use of an earlier
argument, an introductory convention or an unlabelled lemma may be missed.
"""
import argparse
from collections import Counter, defaultdict, deque
from graphlib import CycleError, TopologicalSorter
import json
from pathlib import Path
import re

from build_research_navigation import DEFAULT_ROOT, ENV_RE, LABEL_RE, strip_tex_comment

ROOTS = (
    "ALL-RANK-RECOGNITION", "SEVENTEEN-DIRECT-COVER", "INTRINSIC-COMPONENT-PARAMETERS",
    "GLOBAL-INDEXED-PARAMETERS", "GRADED-FIBER-ATLAS", "ONE-SLOT-ISOMORPHISMS",
    "EXACT-SUPPORT-PERIODS", "SIXTY-FOUR-CLOSURES",
)
PROOF = re.compile(r"\\begin\{proof\}(?:\[[^\]]*\])?(.*?)\\end\{proof\}", re.S)
NAMED_PROOF = re.compile(
    r'\\begin\{proof\}\[(?:定理|系|命題|補題)\\ref\{((?:thm|lem|prop|cor):[^}]+)\}'
    r'の[^\]]*証明\].*?\\end\{proof\}', re.S)
REF = re.compile(r"\\ref\{((?:thm|cor|lem|prop):[^}]+)\}")
SCRIPT = re.compile(r"(?:computations/|scripts/|code/)?[\w.-]+\.py\b")


def index(root):
    records = {}
    for path in sorted((root / 'research/results').glob('*.json')):
        for record in json.loads(path.read_text()).get('results', []):
            key = record['id']
            if key in records:
                raise ValueError(f'Duplicate result {key}')
            records[key] = record
    blocks = {}
    file_scripts = {}
    files = {}
    for path in sorted((root / 'sections').glob('*.tex')):
        text = '\n'.join(strip_tex_comment(line) for line in path.read_text().splitlines())
        file_scripts[path.relative_to(root).as_posix()] = set(SCRIPT.findall(text.replace(r'\_', '_')))
        # A named proof can follow several intervening lemmas. Move the
        # whole proof, including scripts and citations, to its own statement.
        named = defaultdict(list)

        def collect(match):
            named[match[1]].append(match[0])
            return '\n'

        text = NAMED_PROOF.sub(collect, text)
        offsets = [0] + [m.start() for m in ENV_RE.finditer(text)] + [len(text)]
        for a, b in zip(offsets, offsets[1:]):
            block = text[a:b]
            for label in LABEL_RE.findall(block):
                if label in blocks:
                    raise ValueError(f'Ambiguous label {label}')
                blocks[label] = '\n'.join([block, *named.pop(label, [])])
                files[label] = path.relative_to(root).as_posix()

        if named:
            raise ValueError(f"Named proof has no statement in {path}: {sorted(named)}")

    # A proof may cite the master file, one section, or multiple named
    # results. Only resolve labels whose physical source agrees.
    by_file = defaultdict(list)
    for label, path in files.items():
        if label.startswith(('thm:', 'prop:', 'cor:', 'lem:')):
            by_file[path].append(label)

    def locations(address):
        if address in by_file:
            return by_file[address]
        path, sep, tail = address.partition(':')
        if not sep or not (path in by_file or path == 'papers/nc-p3.tex'):
            return []
        labels = []
        for token in re.split(r'\s*(?:;|,| and )\s*', tail.strip()):
            if token.startswith('sections/'):
                path, _, token = token.partition(':')
            if token not in files:
                return []
            if path != 'papers/nc-p3.tex' and files[token] != path:
                return []
            labels.append(token)
        return labels

    expansion = defaultdict(set)

    def canonical(key):
        address = records[key]['proof'] if key in records else key
        labels = locations(address)
        if len(labels) == 1:
            return labels[0]
        if labels:
            expansion[key].update(labels)
        return key

    members = defaultdict(list)
    metadata = defaultdict(set)
    internal = defaultdict(list)
    citations = defaultdict(set)
    scripts = defaultdict(set)
    for key, record in records.items():
        node = canonical(key)
        members[node].append(key)
        for dep in record.get('dependencies', []):
            if canonical(dep) == node and dep != key and dep in records:
                internal[node].append((key, dep))
            else:
                metadata[node].add(canonical(dep))
        scripts[node].update(SCRIPT.findall(str(record.get('verification', '')).replace(r'\_', '_')))
    # Retain distinct record-to-record edges within a shared theorem.
    for pairs in internal.values():
        local = TopologicalSorter()
        for target, source in pairs:
            local.add(target, source)
        local.prepare()
    context = {}
    for node, block in blocks.items():
        env = ENV_RE.match(block)
        statement = block.partition(r'\end{' + env[1] + '}')[0] if env else ''
        proofs = '\n'.join(PROOF.findall(block))
        context[node] = {
            'statement_refs': sorted(set(REF.findall(statement)) - {node}),
            'section_refs': sorted(set(re.findall(r'\\ref\{(sec:[^}]+)\}', proofs))),
            'literature': sorted({key.strip() for keys in
                                  re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]+)\}', proofs)
                                  for key in keys.split(',')}),
            'section_scripts': sorted(file_scripts[files[node]]) if node.startswith('sec:') else [],
            'block_scripts': sorted(set(SCRIPT.findall(block.replace(r'\_', '_')))),
        }
        for proof in PROOF.findall(block):
            citations[node].update(REF.findall(proof))
            scripts[node].update(SCRIPT.findall(proof.replace(r'\_', '_')))
        citations[node].discard(node)
    return canonical, records, members, metadata, citations, files, scripts, internal, expansion, context


def trace(root, seeds, declared_only=False, *, include_statements=False):
    canonical, records, members, metadata, citations, files, scripts, internal, expansion, context = index(root)
    pred = {}
    graph = {}
    for seed in seeds:
        v = canonical(seed)
        if v not in members and v not in files and v not in expansion:
            raise ValueError(f'Unknown starting label or result {seed}')
        pred[v] = None
    queue = deque(pred)
    while queue:
        v = queue.popleft()
        graph[v] = sorted(metadata[v] | (set() if declared_only else citations[v] | expansion[v]))
        # These are additional entry points, not logical edges. Traverse
        # their proofs and further statements until no new label is found.
        if include_statements:
            for label in context.get(v, {}).get('statement_refs', ()):
                if label not in files:
                    raise ValueError(f'Unknown statement reference {label} in {v}')
                if label not in pred:
                    pred[label] = None
                    queue.append(label)
        for u in graph[v]:
            if u not in pred:
                pred[u] = v
                queue.append(u)
    try:
        order = list(TopologicalSorter(graph).static_order())
        cycle = []
    except CycleError as error:
        order = []
        cycle = error.args[1]
    selected = {k for v in graph for k in members[v]}
    sources = {files[v] for v in graph if v in files}
    unlinked = sorted(v for v in graph if v not in files and not members[v] and not expansion[v])
    tests = sorted({s for v in graph for s in scripts[v]})
    summary = dict(nodes=len(graph), results=len(selected), labelled_sources=len(sources),
                   records_without_single_label=sum(len(members[v]) for v in graph if v not in files),
                   labels_without_record=sum(v in files and not members[v] for v in graph),
                   grouped_sources=sum(bool(expansion[v]) for v in graph),
                   other_inputs=len(unlinked), script_mentions=len(tests),
                   same_label_edges=sum(len(internal[v]) for v in graph), cycle=cycle)
    details = {v: dict(source=files.get(v), records=members[v], internal=internal[v],
                       declared=sorted(metadata[v]), locations=sorted(expansion[v]),
                       proof_refs=sorted(citations[v]), scripts=sorted(scripts[v])) for v in graph}
    # Statement links include definitions and forward references. Never turn
    # them into logical dependencies just because they occur in a statement.
    outside = defaultdict(lambda: defaultdict(list))
    for v in sorted(graph):
        for kind, items in context.get(v, {}).items():
            if kind == 'section_scripts':
                continue
            for name in items:
                if kind == 'literature' or (name not in graph and name not in tests):
                    outside[kind][name].append(v)
    for label in list(outside.get('section_refs', {})):
        for name in context[label]['section_scripts']:
            if name not in tests:
                outside['section_scripts'][name].append(label)
    report = dict(context=outside, summary=summary, nodes=details, order=order, other_inputs=unlinked,
                  script_mentions=tests, statuses=Counter(records[k]['status'] for k in selected))
    return report, pred, canonical


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('start', nargs='*', help='result IDs or section labels')
    parser.add_argument('--declared-only', action='store_true')
    parser.add_argument('--context', action='store_true', help='show additional review links outside the traced graph')
    parser.add_argument('--trace', help='show one shortest route to this result or label')
    parser.add_argument('--json', action='store_true', help='include the review queue and scripts')
    args = parser.parse_args()
    report, pred, canonical = trace(DEFAULT_ROOT, args.start or ROOTS, args.declared_only)
    if args.trace:
        v = canonical(args.trace)
        if v not in pred:
            parser.error('No recorded path. Implicit uses are not ruled out.')
        path = []
        while v is not None:
            path.append(v)
            v = pred[v]
        print(' -> '.join(reversed(path)))
    else:
        output = report if args.json else report['context'] if args.context else report['summary']
        print(json.dumps(output, ensure_ascii=False, indent=2))
    if report['summary']['cycle']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
