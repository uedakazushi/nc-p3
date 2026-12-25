"""The five letters from the alternating group, lift ambiguities, and trace octad."""
from itertools import permutations, product
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_polar_net import alternating
from cubic_luroth_trace_form import net, P

S = list(permutations(range(5)))
ID = S[0]


def even(a):
    return sum(x > y for i, x in enumerate(a) for y in a[i+1:]) % 2 == 0


def compose(a, b):
    return tuple(a[j] for j in b)


def inverse(a):
    return tuple(a.index(i) for i in ID)


def conjugate(x, a):
    return compose(compose(x, a), inverse(x))


A = list(filter(even, S))


def klein():
    involutions = [a for a in A if a != ID and compose(a, a) == ID]
    return {frozenset(b for b in A if compose(a, b) == compose(b, a)) for a in involutions}


def fixed(k):
    i, = [i for i in ID if all(a[i] == i for a in k)]
    return i


def letters():
    k = sorted(klein(), key=fixed)
    return [tuple(fixed([conjugate(x, a) for a in v]) for v in k) for x in S]


def fifths():
    a = (1, 2, 3, 4, 0)
    b = compose(a, a)
    return [set(conjugate(x, g) for x in A) for g in (a, b)]


def signs():
    # Difference signs at the eight reflections. Restrict to the even subgroup.
    return Counter(tuple(k ^ a[0] for k in a[1:]) for a in product((0, 1), repeat=8) if sum(a) % 2 == 0)


if __name__ == '__main__':
    print('four-groups and conjugations:', len(klein()), len(set(letters())))
    print('class sizes:', [len(x) for x in fifths()])
    print('choices of character and multiplicities:', Counter(signs().values()))
    print('trace alternating determinant mod 101:', alternating(net()).det() % P)
