"""The 36 A7 systems, a seven-cycle and a cyclic orbit at a pole.

This is an independent finite check of the obstruction proved in the text.
The 35 nonzero labels are four-sets modulo complementation. The missing
letter in a chosen representative is 7. We work with the 36 images of R
and the 8! permutations, hence quotient out the central sign.
"""

from collections import Counter
from itertools import combinations, permutations

MASKS = (0,) + tuple(sum(1 << j for j in s) for s in combinations(range(7), 4))
LABEL = {m: i for i, m in enumerate(MASKS)}
SEVEN = (1, 2, 3, 4, 5, 6, 0, 7)


def normalized(mask):
    return mask if mask < 128 else mask ^ 255


def permutation(p):
    return bytes(LABEL[normalized(sum(
        1 << p[i] for i in range(7) if m & (1 << i)))] for m in MASKS)


def reflection(i):
    # The affine symplectic transformation at MASKS[i].
    a = MASKS[i]
    return bytes(LABEL[m if (a & m).bit_count() % 2 else m ^ a]
                 for m in MASKS)


def cycle(p, start=0):
    j = start
    answer = []
    while True:
        answer.append(j)
        j = p[j]
        if j == start:
            return tuple(answer)


def enumerate_cycles():
    """Length of the cycle through R and whether the seven-cycle preserves it."""
    x = permutation(SEVEN)
    tables = [bytes.maketrans(bytes(range(36)), reflection(i)) for i in range(36)]
    sizes, stable = Counter(), Counter()
    for p in permutations(range(8)):
        v = permutation(p)
        for t in tables:
            o = cycle(v.translate(t))
            d = len(o)
            sizes[d] += 1
            if d % 7 == 1 and {x[a] for a in o} == set(o):
                stable[d] += 1
    return sizes, stable


def node_profiles():
    """Order vectors for a node with local permutation (7,1)."""
    a = (-7,) + (1,)*7
    answers = set()
    for m in MASKS[1:]:
        signs = tuple(1 if m & (1 << i) else -1 for i in range(8))
        shift, r = divmod(sum(x*y for x, y in zip(signs, a)), 4)
        assert not r
        answers.add(tuple(sorted(x-shift*y for x, y in zip(a, signs))))
    return answers


def four_sets():
    """Character supports for the minimal transitive action of order 56."""
    v = [1, 2, 4]
    for i in range(4):
        v.append(v[i+1] ^ v[i])
    assert v[-2] ^ v[-3] == v[0] and v[-1] ^ v[-2] == v[1]
    return [tuple(i for i, a in enumerate(v) if (a & character).bit_count() % 2)
            for character in range(1, 8)]


def j_invariant(indices):
    from sympy import Symbol, cyclotomic_poly, invert, rem
    z = Symbol('z')
    a, b, c, d = [z**i for i in indices]
    p, q = (a-c)*(b-d), (a-d)*(b-c)
    f = cyclotomic_poly(7, z)
    return rem(256*(p**2-p*q+q**2)**3*invert(p**2*q**2*(p-q)**2, f, z), f, z)


if __name__ == '__main__':
    lengths, kept = enumerate_cycles()
    print('All cyclic orbit lengths:', sorted(lengths.items()))
    print('Stable under a seven-cycle:', sorted(kept.items()))
    print('Node with inertia seven:', sorted(node_profiles()))
    assert sum(lengths.values()) == 36*40320 and kept == {1: 40320}
    assert node_profiles() == {(-5, -1, -1, -1, -1, 3, 3, 3)}
    print('Seven elliptic quotients:', [j_invariant(s) for s in four_sets()])
