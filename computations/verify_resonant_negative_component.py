#!/usr/bin/env python3
"""Exact inclusion of every resonant W_theta in the marked 2-torsion component Q_{4,2}.

Use the already verified mixed tensor from verify_resonant_period_two, change to
an explicit regular Klein character frame, untwist its bicharacter cocycle, and
check opposite bisymmetry and the four adjacent color ranks over Q[a,p]/(a^4+1).
There is no numerical specialization in a or p.  The component implication uses
thm:klein-bisymmetric-irreducible; ambient smoothness additionally uses the
independent uniform tangent-dimension certificate.
"""
import json
from collections import defaultdict
from itertools import combinations, product

import sympy as sp
from verify_resonant_period_two import a, p, red, clean, tensor

K = range(4)
WORDS = tuple(product(K, repeat=4))


def transform(source, matrices):
    target = defaultdict(lambda: sp.S.Zero)
    for word, value in source.items():
        terms = {(): value}
        for slot, letter in enumerate(word):
            terms = {prefix + (row,): coefficient * matrices[slot][row, letter]
                     for prefix, coefficient in terms.items()
                     for row in K if matrices[slot][row, letter] != 0}
        for word2, coefficient in terms.items():
            target[word2] += coefficient
    return clean(target)


def character_bases():
    # Column order: t, u-i*t (or u in slot 3), x+a^(-2n)y, x-a^(-2n)y.
    result = []
    for n in K:
        matrix = sp.zeros(4)
        matrix[3, 0] = 1
        matrix[0, 1] = 1
        matrix[3, 1] = -a**2 if n < 3 else 0
        matrix[1, 2] = matrix[1, 3] = 1
        matrix[2, 2] = a**(-2*n)
        matrix[2, 3] = -a**(-2*n)
        result.append(matrix.applyfunc(red))
    assert all(red(matrix.det()) != 0 for matrix in result)
    return result


def cocycle(word):
    # mu(j,k)=(-1)^(j_hi*k_lo), cumulative tensor twist.
    exponent = sum((word[r] >> 1) * (word[s] & 1)
                   for r in K for s in range(r+1, 4))
    return (-1)**exponent


def color_blocks(source, total_character=1):
    return [sp.Matrix(4, 4, lambda j, k:
                      source.get((j, j ^ h, k, k ^ h ^ total_character), 0))
            for h in K]


def main():
    source = tensor(p, sp.Rational(1, 2), 1, 1)
    bases = character_bases()
    klein = transform(source, [matrix.inv().applyfunc(red) for matrix in bases])
    assert all(word[0] ^ word[1] ^ word[2] ^ word[3] == 1 for word in klein)
    untwisted = clean({word: value * cocycle(word) for word, value in klein.items()})
    diagonal = [1, 1, a**2, a**2]
    positive = clean({word: value * diagonal[word[0]] * diagonal[word[1]]
                      for word, value in untwisted.items()})
    for word in WORDS:
        even_swap = (word[2], word[1], word[0], word[3])
        odd_swap = (word[0], word[3], word[2], word[1])
        assert red(positive.get(word, 0)-positive.get(even_swap, 0)) == 0
        assert red(positive.get(word, 0)-positive.get(odd_swap, 0)) == 0
    blocks = color_blocks(positive)
    printed_zero = sp.Matrix([1, 0, -a**2/2, -a**2/2]) * sp.Matrix([[1, -1, sp.Rational(1, 4), sp.Rational(1, 4)]])
    printed_two = sp.Matrix([
        [p/2, -a**3/2, -a**2/2, sp.Rational(1, 4)],
        [-a**3/2, 0, 0, a**2/2],
        [sp.Rational(1, 4), a**2/2, a/2, a**3/2+a**2*p/2],
        [-a**2/2, 0, 0, a/2],
    ])
    assert all(red(value) == 0 for value in blocks[0]-printed_zero)
    assert all(red(value) == 0 for value in blocks[2]-printed_two)
    assert blocks[1] == blocks[0].T and blocks[3] == blocks[2].T
    expected_ranks = [1, 1, 2, 2]
    for matrix, rank in zip(blocks, expected_ranks):
        for rows in combinations(K, rank+1):
            for columns in combinations(K, rank+1):
                assert red(matrix.extract(rows, columns).det()) == 0
        if rank == 1:
            assert red(matrix[0, 0]) == 1
        else:
            assert red(matrix.extract([0, 1], [0, 1]).det()) == a**2/4
    # Translate both even character labels by 2, preserving opposite symmetry.
    translated = {(word[0] ^ 2, word[1], word[2] ^ 2, word[3]): value
                  for word, value in positive.items()}
    for word in WORDS:
        shifted_word = (word[0] ^ 2, word[1], word[2] ^ 2, word[3])
        assert cocycle(shifted_word) * cocycle(word) == (-1)**((word[1] & 1)+(word[2] & 1))
    translated_blocks = color_blocks(translated)
    for h in K:
        # The simultaneous row/column permutation does not change rank.
        expected = blocks[h ^ 2].extract([2, 3, 0, 1], [2, 3, 0, 1])
        assert translated_blocks[h] == expected
    print(json.dumps({
        'field': 'Q[a,p]/(a^4+1)',
        'family': 'W_theta=T(p,1/2,1,1), theta=p+a/2',
        'character_frame': '(t,u-a^2*t,x+a^(-2n)*y,x-a^(-2n)*y); slot 3 uses u',
        'total_character': 1,
        'cocycle': 'mu(j,k)=(-1)^(j_hi*k_lo)',
        'untwisted_rescaling': 'diag(1,1,a^2,a^2) in slots 0 and 1',
        'opposite_bisymmetry': 'PASS: both swaps in all 256 coefficients',
        'color_ranks_before_translation': expected_ranks,
        'color_ranks_after_even_translation_by_2': [2, 2, 1, 1],
        'uniform_nonzero_minors': ['1', '1', 'a^2/4', 'a^2/4'],
        'component_theorem': 'thm:klein-bisymmetric-irreducible',
        'conclusion': 'Every W_theta lies in the known negative component of projective dimension 64'
    }, indent=2))


if __name__ == '__main__':
    main()
