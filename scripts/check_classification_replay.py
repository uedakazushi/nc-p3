#!/usr/bin/env python3
"""Match original and corrected runs to a fresh command plan, without hiding failures."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

from replay_classification import ROOT, ROOTS, review_plan
import replay_inputs


# In particular, Singular diagnostics can be present even on status zero.
ERROR = re.compile(rb'^\s*\?\s|traceback \(most recent call last\)|assertionerror|'
                   rb'\b(error|exception|timeout|invalid|warning|aborted)\b|'
                   rb'not found|no such file|segmentation fault|killed|failed\b', re.I | re.M)


def digest(plan):
    text = json.dumps(plan, sort_keys=True, indent=2) + '\n'
    return sha256(text.encode()).hexdigest()


def check(expected, directories):
    history = {}
    previous = []
    refreshed = []
    for directory in directories:
        plan = json.loads((directory/'plan.json').read_text())
        for name, commands in plan.items():
            if expected.get(name) != commands:
                raise ValueError(f'unexpected or changed commands for {name}')
            statuses = json.loads((directory/(name+'.json')).read_text())
            data = (directory/(name+'.log')).read_bytes()
            if (not isinstance(statuses, list) or not statuses or
                    any(type(code) is not int for code in statuses) or
                    len(statuses) > len(commands) or any(statuses[:-1]) or
                    (not statuses[-1] and len(statuses) != len(commands))):
                raise ValueError(f'invalid or incomplete status record for {name}')
            if name in history:
                if history[name] == [0]*len(commands):
                    refreshed.append(name)
                else:
                    previous.append({'group': name, 'exit_codes': history[name]})
            history[name] = statuses
            if not statuses[-1]:
                if not data.strip():
                    raise ValueError(f'empty log for {name}')
                if (name == 'verify_central_window_cutoff' and data.strip() ==
                        b'Polynomial four-window certified through 16; failed-cut and failed-centrality controls distinguished.'):
                    continue
                match = ERROR.search(data)
                if match:
                    raise ValueError(f'inspect {name}: {match.group()!r}')
    missing = sorted(set(expected)-history.keys())
    failed = sorted(k for k, codes in history.items() if codes[-1])
    if missing or failed:
        raise ValueError(f'missing {missing}, unsuccessful {failed}')
    return dict(groups=len(expected), commands=sum(map(len, expected.values())),
                plan_sha256=digest(expected), superseded_failures=previous, repeated_groups=sorted(refreshed),
                scope='Command and log checks only. No certification of proof scope or source versions.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('runs', type=Path, nargs='+', help='directories in run order, corrections last')
    p.add_argument('--extended', action='store_true')
    p.add_argument('--bind-sources', action='store_true',
                   help='require every run to match the local inputs and stored output hashes')
    p.add_argument('--root', action='append', help='select a result or label instead of the eight defaults')
    args = p.parse_args()
    plan = review_plan(args.root or ROOTS, args.extended)
    bound = replay_inputs.compare(ROOT, args.runs) if args.bind_sources else None
    result = check(plan, args.runs)
    if bound is not None:
        result['binding'] = bound
        result['scope'] = ('Command, log and local input checks only. External tools, '
                           'runtime and mathematical scope require independent review.')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
