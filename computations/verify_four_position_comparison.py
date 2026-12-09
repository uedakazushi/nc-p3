#!/usr/bin/env python3
"""Exact four-position witnesses, with no external coefficient tables.

--input JSON takes a row-major 256-entry `tensor`, optional `symbols`, and
four 4-by-4 `changes`. Modes: `quantum` compares all coefficients with
`quantum_parameters` (01,02,03,12,13,23), up to a nonzero scalar;
`cocycle_bisymmetric` applies the Klein cocycle and `even`, `odd` matrices
at positions 2,3, then verifies both symmetries, total character 1, and
color ranks (2,2,1,1). All changes are required to be invertible over the
specified exact function field. Specialization of denominators is a
separate proof obligation. Private source adapters are not stored here.
"""
import argparse
import json
from itertools import combinations, permutations, product
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix

WORDS = list(product(range(4), repeat=4))
INDEX = {w: n for n, w in enumerate(WORDS)}
PAIRS = list(combinations(range(4), 2))


def move(w, matrix, position):
    out = [0] * 256
    for word, value in zip(WORDS, w):
        if value:
            for j in range(4):
                out[INDEX[word[:position] + (j,) + word[position+1:]]] += value * matrix[j][word[position]]
    return out


def cocycle(word):
    return (-1) ** sum((a >> 1) * (b & 1)
                       for n, a in enumerate(word) for b in word[n+1:])


def swapped(word, a, b):
    out = list(word)
    out[a], out[b] = out[b], out[a]
    return tuple(out)


def quantum(q):
    q = dict(zip(PAIRS, q))
    values = {word: sp.prod(-q[j, i] for n, i in enumerate(word)
                            for j in word[n+1:] if i > j)
              for word in permutations(range(4))}
    return [values.get(word, 0) for word in WORDS]


def opposite_matrix(w, position):
    """Coefficients of H^(position)w minus its opposite-position swap."""
    out = sp.zeros(256, 16)
    for word, value in zip(WORDS, w):
        if value:
            for j in range(4):
                target = word[:position] + (j,) + word[position+1:]
                column = 4*j + word[position]
                out[INDEX[target], column] += value
                out[INDEX[swapped(target, position-2, position)], column] -= value
    return out


def certificate(path):
    data = json.loads(Path(path).read_text())
    symbols = tuple(sp.Symbol(name) for name in data.get('symbols', []))
    domain = sp.QQ_I.frac_field(*symbols) if symbols else sp.QQ_I
    def parse(value):
        expr = sp.sympify(value, locals={str(x): x for x in symbols} | {'I': sp.I})
        assert expr.free_symbols <= set(symbols) and not expr.has(sp.Float)
        return domain.from_sympy(expr)
    determinants = []
    def matrix(values):
        assert len(values) == 4 and all(len(row) == 4 for row in values)
        out = [[parse(v) for v in row] for row in values]
        det = DomainMatrix(out, (4, 4), domain).det()
        assert det
        determinants.append(str(sp.factor(domain.to_sympy(det))))
        return out
    assert len(data['tensor']) == 256 and len(data['changes']) == 4
    w = [parse(v) for v in data['tensor']]
    for position, values in enumerate(data['changes']):
        w = move(w, matrix(values), position)
    result = {'mode': data['mode'], 'change_determinants': determinants}
    if data['mode'] == 'quantum':
        q = [parse(v) for v in data['quantum_parameters']]
        assert len(q) == 6 and all(q)
        target = quantum(q)
        scale = w[INDEX[(0, 1, 2, 3)]]
        assert scale and all(not (v - scale*u) for v, u in zip(w, target))
        result['scale'] = str(domain.to_sympy(scale))
        result['coefficient_equalities'] = 256
    elif data['mode'] == 'cocycle_bisymmetric':
        assert all(not v or word[0]^word[1]^word[2]^word[3] == 0
                   for word, v in zip(WORDS, w))
        w = [cocycle(word)*v for word, v in zip(WORDS, w)]
        even, odd = matrix(data['even']), matrix(data['odd'])
        assert all(not even[i][j] or i == j for i in range(4) for j in range(4))
        assert all(not odd[i][j] or i == j^1 for i in range(4) for j in range(4))
        w = move(move(w, even, 2), odd, 3)
        assert all(not v or word[0]^word[1]^word[2]^word[3] == 1
                   for word, v in zip(WORDS, w))
        assert all(not (v - w[INDEX[swapped(word, 0, 2)]]) and
                   not (v - w[INDEX[swapped(word, 1, 3)]])
                   for word, v in zip(WORDS, w))
        ranks = []
        for h in range(4):
            block = [[w[INDEX[(i, i^h, k, k^h^1)]] for k in range(4)] for i in range(4)]
            ranks.append(DomainMatrix(block, (4, 4), domain).rank())
        assert ranks == [2, 2, 1, 1]
        result['color_ranks'] = ranks
        result['two_symmetries'] = 'PASS: all 256 coefficients each'
    else:
        raise ValueError('Unsupported comparison mode')
    return result


def self_check():
    # Moving the last character by 1 changes the cocycle only by three
    # independent one-position signs. This transports the negative sheet.
    for word in WORDS:
        shifted = word[:3] + (word[3]^1,)
        assert cocycle(shifted) == cocycle(word) * (-1)**sum(a >> 1 for a in word[:3])
    q = [sp.Integer(v) for v in (2, 3, 5, 7, 11, 13)]
    w = quantum(q)
    for word in permutations(range(4)):
        for p in range(3):
            if word[p] < word[p+1]:
                assert w[INDEX[swapped(word, p, p+1)]] == -dict(zip(PAIRS, q))[word[p:p+2]] * w[INDEX[word]]
    # Closed obstruction to the reversible component, for the public B_i.
    bi = quantum([1, 1, 1, sp.I, -sp.I, sp.I])
    minors = []
    for position in (2, 3):
        matrix = opposite_matrix(bi, position)
        domain_matrix = DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ_I)
        rows = domain_matrix.transpose().rref()[1]
        assert len(rows) == 16
        determinant = DomainMatrix.from_Matrix(matrix[list(rows), :]).convert_to(sp.QQ_I).det()
        assert determinant
        minors.append({'position': position, 'rows': list(rows),
                       'determinant': str(sp.QQ_I.to_sympy(determinant))})
    return {'cocycle_transport': '256 exact signs', 'quantum_coefficients': 'all adjacent swaps',
            'public_B_i_opposite_full_rank_minors': minors}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input')
    args = parser.parse_args()
    print(json.dumps({'status': 'PASS', **(certificate(args.input) if args.input else self_check())}, indent=2))
