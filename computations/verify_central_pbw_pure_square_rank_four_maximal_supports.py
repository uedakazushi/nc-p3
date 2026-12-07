"""Enumerate maximal rank-four attraction supports using exact PPL arithmetic.

Run with pplpy installed. Counts omit the four fixed diagonal words.
"""

from collections import Counter
from itertools import product
from ppl import C_Polyhedron, Linear_Expression, Variable
from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES

WORDS = {tuple((letter-position) % 4 for position, letter in enumerate(word)): label
         for word, label in CLASSES.items() if label != 4}


def maximal_supports(regime):
    variables = [Variable(j) for j in range(12)]
    a, b, m = variables[9:]
    heights = (a+b, 2*a, 2*(a+b), 2*b, 0, 2*m)
    # a,b,m represent A,B,M; the first nine variables represent twice lambda.
    weights = [
        heights[label] + sum(
            ((word[pos] == letter) - (word[3] == letter)) * variables[3*pos+letter]
            for pos in range(3) for letter in range(3)
        )
        for word, label in WORDS.items()
    ]
    if regime == "a_lt_b":
        equations, strict = [m == 2*a], [a, b-a]
    elif regime == "b_lt_a":
        equations, strict = [m == 2*b], [b, a-b]
    elif regime == "equal":
        equations, strict = [a == b, m == 2*a], [a]
    elif regime == "cancel":
        equations, strict = [a == b], [a, m-2*a]
    else:
        raise ValueError(regime)
    strict = [Linear_Expression(form) for form in strict]
    cone = C_Polyhedron(12, "universe")
    for constraint in equations + [w >= 0 for w in weights + strict]:
        cone.add_constraint(constraint)
    generators = list(cone.minimized_generators())
    assert not any(generator.is_line() for generator in generators)

    def evaluate(form, ray):
        return sum(form.coefficient(v) * ray.coefficient(v) for v in variables)

    witnesses = [set() for _ in strict]
    rays = [g for g in generators if g.is_ray()]
    for ray in rays:
        support = frozenset(j for j,w in enumerate(weights) if evaluate(w, ray) == 0)
        for i, form in enumerate(strict):
            if evaluate(form, ray) > 0:
                witnesses[i].add(support)
    found = {frozenset.intersection(*parts) for parts in product(*witnesses)}
    maximal = set()
    for support in sorted(found, key=len, reverse=True):
        if not any(support < other for other in maximal):
            maximal.add(support)
    words = tuple(WORDS)
    return len(rays), {frozenset(words[j] for j in support) for support in maximal}


if __name__ == "__main__":
    unequal = {9: 32, 10: 16, 12: 16, 16: 16, 18: 32, 20: 32, 24: 32, 26: 8, 28: 8}
    expected = {
        "a_lt_b": (112, unequal),
        "b_lt_a": (112, unequal),
        "equal": (92, {10: 48, 24: 8, 26: 12, 28: 24}),
        "cancel": (93, {10: 48, 24: 12, 26: 8, 27: 16, 28: 8}),
    }
    for regime, answer in expected.items():
        rays, supports = maximal_supports(regime)
        counts = Counter(map(len, supports))
        assert (rays, counts) == answer
        print(regime, rays, sum(counts.values()), sorted(counts.items()))
