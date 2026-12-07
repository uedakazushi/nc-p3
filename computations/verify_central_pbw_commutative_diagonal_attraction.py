"""Check the matching weights and diagonal limit supports at the polynomial window."""

from collections import Counter
from itertools import permutations, product

from sympy import Matrix


def permute(edges, permutation):
    return frozenset(frozenset(permutation[i] for i in edge) for edge in edges)


def check():
    matchings = (
        ((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)),
    )
    weights = Matrix([
        [1 if i in complement else -1 for i in range(4)]
        for _, complement in matchings
    ])
    assert weights.rank() == 3
    assert weights * Matrix([1, 1, 1, 1]) == Matrix([0, 0, 0])

    supports = {
        frozenset(frozenset(matching[choice]) for matching, choice in zip(matchings, choices)
                  if choice is not None)
        for choices in product((None, 0, 1), repeat=3)
    }
    assert len(supports) == 27
    counts = Counter()
    while supports:
        edges = next(iter(supports))
        orbit = {permute(edges, permutation) for permutation in permutations(range(4))}
        assert orbit <= supports
        supports -= orbit
        incident = set().union(*edges)
        counts[len(edges), 4-len(incident)] += 1
    assert counts == {(0, 4): 1, (1, 2): 1, (2, 1): 1, (3, 1): 1, (3, 0): 1}


if __name__ == "__main__":
    check()
    print("Independent matching weights and five diagonal support classes verified.")
