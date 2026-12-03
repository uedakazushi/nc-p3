#!/usr/bin/env python3
"""Exact vertical-divisor audit for the cuspidal common double centre.

2026-12-03 / v1.  Enumerate the vertical SNC incidence graphs of at most
four simple blowups, preserving nef input degree at every stage.  Check
the original total-transform divisor class and the vanishing of every
positive-degree component's coefficient.  Continuous positions are not
classified by this finite graph check; the accompanying geometric proof
establishes the necessary cover and the interpretation of the graph.
"""
from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path


def initial_state(kind, number):
    assert kind in ('double','other')
    assert number in ((0,2,4) if kind == 'double' else (2,4))
    offset = 2 if kind == 'double' else 1
    size = number+offset
    fibre = [0]*size
    fibre[0] = 1
    if kind == 'double':
        alpha = 1+number//2
        fibre[1] = -1
        root = [0]*size
        root[1] = 1
        curves = {'F':fibre,'E0':root}
        degrees = {'F':0,'E0':2}
        coefficients = {'F':alpha,'E0':alpha-1}
        edges = {frozenset(('F','E0'))}
    else:
        alpha = number//2
        curves = {'F':fibre}
        degrees = {'F':2}
        coefficients = {'F':alpha}
        edges = set()
    return dict(kind=kind,number=number,offset=offset,size=size,alpha=alpha,
        curves=curves,degrees=degrees,coefficients=coefficients,
        edges=edges,steps=[])


def check_class(state):
    target = [0]*state['size']
    target[0] = state['alpha']
    if state['kind'] == 'double':
        target[1] = -1
    for step in range(len(state['steps'])):
        target[state['offset']+step] = -1
    actual = [sum(state['coefficients'][name]*value[i]
                  for name,value in state['curves'].items())
              for i in range(state['size'])]
    assert actual == target, (actual,target)
    assert all(value >= 0 for value in state['degrees'].values())


def choices(state):
    positive = {name for name,degree in state['degrees'].items() if degree > 0}
    # At the common double centre the old fibre direction is excluded by
    # the independently proved nonvertical tangents of the general curve.
    if state['kind'] == 'double':
        positive.discard('F')
    answer = [(name,) for name in sorted(positive)]
    answer += [tuple(sorted(edge)) for edge in sorted(state['edges'],key=lambda e:sorted(e))
               if edge <= positive]
    return answer


def blow_up(state, incident):
    result = copy.deepcopy(state)
    step = len(result['steps'])+1
    name = 'E'+str(step)
    index = result['offset']+step-1
    coefficient = sum(result['coefficients'][old] for old in incident)-1
    for old in incident:
        result['curves'][old][index] -= 1
        result['degrees'][old] -= 1
    vector = [0]*result['size']
    vector[index] = 1
    result['curves'][name] = vector
    result['degrees'][name] = 1
    result['coefficients'][name] = coefficient
    if len(incident) == 2:
        result['edges'].remove(frozenset(incident))
    for old in incident:
        result['edges'].add(frozenset((old,name)))
    result['steps'].append(tuple(incident))
    check_class(result)
    return result


def descendants(steps, root):
    result = [root]
    while True:
        children = [i+1 for i,incident in enumerate(steps)
                    if incident == ('E'+str(result[-1]),)]
        assert len(children) <= 1
        if not children:
            return result
        result.extend(children)


def classify(state):
    steps = state['steps']
    number = state['number']
    if number == 0:
        assert state['kind'] == 'double'
        return 'no_successor'
    ancestor = 'E0' if state['kind'] == 'double' else 'F'
    roots = [i+1 for i,incident in enumerate(steps) if incident == (ancestor,)]
    if len(roots) == 2:
        assert all(len(incident) == 1 for incident in steps)
        branches = [descendants(steps,root) for root in roots]
        assert [len(branch) for branch in branches] == [number//2,number//2]
        assert set(branches[0]+branches[1]) == set(range(1,number+1))
        return 'two_equal_free_chains'
    assert roots == [1]
    assert set(steps[1]) == {ancestor,'E1'}
    assert all(steps[i-1] == ('E'+str(i-1),) for i in range(3,number+1))
    return ('one_chain_second_satellite' if state['kind'] == 'double'
            else 'one_chain_second_in_fibre_direction')


def verify_case(kind,number):
    initial = initial_state(kind,number)
    check_class(initial)
    states = [initial]
    for _ in range(number):
        states = [blow_up(state,incident) for state in states for incident in choices(state)]
    accepted = []
    for state in states:
        if any(state['coefficients'][name] != 0 and degree > 0
               for name,degree in state['degrees'].items()):
            continue
        assert sum(state['coefficients'][name]*degree
                   for name,degree in state['degrees'].items()) == 0
        expected_alpha = (1 if kind == 'double' else 0)+number//2
        assert state['alpha'] == expected_alpha
        accepted.append((classify(state),state))
    expected = ({'no_successor'} if number == 0 else
        {'two_equal_free_chains',
         'one_chain_second_satellite' if kind == 'double'
         else 'one_chain_second_in_fibre_direction'})
    assert {label for label,_ in accepted} == expected
    return dict(number_of_simple_centres=number,
        fibre_coefficient=initial['alpha'],
        all_nef_incidence_sequences=len(states),
        supported_sequences=len(accepted),
        necessary_types=sorted(expected),
        class_identity_checked_at_every_blowup=True,
        positive_degree_coefficients_zero=True,
        witnesses=[dict(type=label,incidences=[list(x) for x in state['steps']],
                        coefficients=state['coefficients'],degrees=state['degrees'])
                   for label,state in accepted])


def verify():
    result = {'double':{},'other':{}}
    for kind,numbers in (('double',(0,2,4)),('other',(2,4))):
        for number in numbers:
            result[kind][str(number)] = verify_case(kind,number)
            print('cusp double joint:',kind,number,
                  'all vertical classes and supported proximity types PASS',flush=True)
    result['scope'] = ('Necessary SNC incidence configurations only; the main proof supplies '
        'the actual-conductor identity, horizontal exclusion, tangent restriction and '
        'the old-node/old-cusp interpretation. No realizability is claimed.')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
