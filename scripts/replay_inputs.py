"""Content checks for local calculation sources and raw run outputs.

This detects accidental changes. It does not attest to the interpreter,
external programs, input provenance or validity of the proofs.
"""
from hashlib import sha256
from pathlib import Path
import json


def file_digest(path):
    return sha256(path.read_bytes()).hexdigest()


def snapshot(root):
    files = {root / p for p in ('requirements.txt', 'requirements-symbolic.txt')}
    for subdir in ('computations', 'scripts'):
        files.update(p for p in (root / subdir).rglob('*')
                     if p.is_file() and '__pycache__' not in p.parts
                     and p.suffix not in ('.pyc', '.pyo'))
    return {p.relative_to(root).as_posix(): file_digest(p) for p in sorted(files)}


def outputs(directory, plan):
    names = ['plan.json'] + [k+s for k in sorted(plan) for s in ('.json', '.log')]
    return {name: file_digest(directory / name) for name in names}


def begin(root, directory):
    before = snapshot(root)
    (directory / 'inputs.json').write_text(json.dumps(before, indent=2)+'\n')
    return before


def finish(root, directory, plan, before):
    after = snapshot(root)
    if before != after:
        raise ValueError('local calculation inputs changed during the run')
    record = dict(inputs=file_digest(directory / 'inputs.json'),
                  outputs=outputs(directory, plan))
    (directory / 'completed.json').write_text(json.dumps(record, indent=2)+'\n')


def compare(root, directories):
    current = snapshot(root)
    seals = []
    for directory in directories:
        completed = directory / 'completed.json'
        if not completed.is_file():
            raise ValueError('missing completed input check for '+str(directory))
        report = json.loads(completed.read_text())
        inputs = directory / 'inputs.json'
        if report['inputs'] != file_digest(inputs) or json.loads(inputs.read_text()) != current:
            raise ValueError('local calculation inputs differ for '+str(directory))
        plan = directory / 'plan.json'
        if report['outputs']['plan.json'] != file_digest(plan):
            raise ValueError('command plan changed for '+str(directory))
        keys = json.loads(plan.read_text())
        if any(Path(key).name != key for key in keys):
            raise ValueError('invalid calculation key')
        if report['outputs'] != outputs(directory, keys):
            raise ValueError('run outputs changed for '+str(directory))
        seals.append(file_digest(completed))
    return dict(files=len(current), inputs_sha256=sha256(
        (json.dumps(current, indent=2)+'\n').encode()).hexdigest(), records_sha256=seals)
