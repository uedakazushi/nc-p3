"""Exhaustive support proof for the 0123 closed-limit gate (characteristic zero).

No parameter samples: rank-one rectangles propagate nonvanishing, and integer
support weights certify the secondary contraction and stabilizer torus ranks.
"""
from itertools import combinations, permutations, product
import json
import sympy as sp
from verify_simple_weight_torus import monomial_chart


def verify():
    positions = range(4)
    rotate = lambda w, i: w[i:] + w[:i]
    words = {w for w in product(positions, repeat=4) if sum(w) == 6
             and all(0 < sum(rotate(w, i)[:2]) < 6 for i in positions)}
    permutations_support = set(permutations(positions))
    alternating = {(0, 3, 0, 3), (3, 0, 3, 0)}
    low_square = {w for w in words if sorted(w) == [1, 1, 1, 3]}
    high_square = {w for w in words if sorted(w) == [0, 2, 2, 2]}
    optional = {(1, 2, 1, 2), (2, 1, 2, 1)}
    assert (len(words), len(low_square), len(high_square)) == (40, 4, 4)
    rectangles = []
    for cut in positions:
        for weight in (1, 2, 4, 5):
            rows = [ij for ij in product(positions, repeat=2) if sum(ij) == weight]
            cols = [ij for ij in product(positions, repeat=2) if sum(ij) == 6-weight]
            for a, b in combinations(rows, 2):
                for c, d in combinations(cols, 2):
                    rectangles.append(tuple(rotate(p+q, (-cut) % 4)
                                            for p, q in ((a,c),(a,d),(b,c),(b,d))))
    def closure(seed):
        nonzero = set(seed)
        steps = 0
        while True:
            additions = {w for rect in rectangles if len(set(rect)-nonzero) == 1
                         for w in rect} - nonzero
            if not additions:
                return nonzero, steps
            nonzero |= additions
            steps += 1
    propagation = []
    core = permutations_support | alternating
    for seed in sorted(high_square):
        nonzero, steps = closure(core | low_square | {seed})
        assert nonzero == words - optional
        propagation.append({'seed': seed, 'rounds': steps, 'nonzero': len(nonzero)})
    eta = (0, 1, 0, 1)
    for w in words - high_square:
        assert sum(eta[j] for j in w)-2 == (2 if w in low_square else 0)
    def incidence_rank(support):
        return sp.Matrix([[int(w[i] == j) for i,j in product(positions, repeat=2)]
                          for w in sorted(support)]).rank()
    ranks = {name: incidence_rank(support) for name, support in
             (('core', core), ('with_low_square', core | low_square),
              ('all_without_high_square', words - high_square),
              ('possible_contracted_support', words - high_square - low_square))}
    assert ranks == {'core':11, 'with_low_square':12,
                     'all_without_high_square':12, 'possible_contracted_support':11}
    # One tensor scalar and the four slot scalars are removed: rank(T_fix)=13-rank.
    chart, _, _ = monomial_chart()
    assert set(chart) == words
    return {'coefficient_field':'any algebraically closed characteristic-zero field',
            'all_supported_words':len(words), 'rank_one_rectangles':len(rectangles),
            'all_high_square_seeds':propagation, 'incidence_ranks':ranks,
            'secondary_weights':eta, 'result':'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2))
