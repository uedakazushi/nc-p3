"""Check cubic obstructions for maximal commutator rank and arithmetic weights."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations

from sympy import EmptySet, Matrix, Poly, expand, linsolve, symbols, sympify

from verify_central_pbw_commutative_jacobian_limits import PAIRS, SYMMETRIC_PAIRS, VARIABLES
from verify_central_pbw_commutative_rank_six_limit import transform


X, Y, Z, W = VARIABLES
LEADING = (
    (-4*X**2, 4*X*Y, 4*X*Z-4*Y**2, -4*X*Z, -4*X*W+4*Y*Z, 4*Y*W-4*Z**2),
    (5*X**2, 5*X*Y, 5*X*Z, 3*X*Z+Y**2, 7*X*W+Y*Z, 7*Y*W-3*Z**2),
)
GAUGES = {
    3: ("a2303", "a2312"),
    4: ("a0300", "a1200"),
    5: ("a1300",),
}


def gauge_check():
    a, b, c = symbols("a b c")
    changes = (
        Matrix([[1, 0, 0, 0], [a, 1, 0, 0], [0, b, 1, 0], [0, 0, c, 1]]),
        Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [a, 0, 1, 0], [0, b, 0, 1]]),
        Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [a, 0, 0, 1]]),
    )
    coordinates = (((5, X*W), (5, Y*Z)), ((2, X**2), (3, X**2)), ((4, X**2),))
    expected = (
        ((4*a+4*b, -12*b+4*c), (4*a+4*b, -8*a), (-8*a,)),
        ((7*a-7*b, -7*b+7*c), (5*a-5*b, 8*a), (12*a,)),
    )
    for leading, shifts in zip(LEADING, expected):
        for change, entries, expected_shift in zip(changes, coordinates, shifts):
            image = transform(leading, change)
            shifts = tuple(Poly(image[row], *VARIABLES).coeff_monomial(m) for row, m in entries)
            assert shifts == expected_shift


def graph_coefficients(leading):
    coefficients = {}
    for pair, leading_graph in zip(PAIRS, leading):
        for i, j in SYMMETRIC_PAIRS:
            loss = sum(pair)-i-j
            if loss > 1:
                value = symbols("a" + "".join(map(str, pair + (i, j))))
            elif loss == 1:
                value = Poly(leading_graph, *VARIABLES).coeff_monomial(VARIABLES[i]*VARIABLES[j])
            else:
                value = sympify(0)
            coefficients[pair, i, j] = value
    return coefficients


def normal_form_reductions(coefficients):
    def rewrite(pair):
        i, j = pair
        yield (i, j), sympify(1)
        for a, b in SYMMETRIC_PAIRS:
            value = coefficients[pair, a, b]
            if value and a == b:
                yield (a, b), -value
            elif value:
                yield (a, b), -value/2
                yield (b, a), -value/2

    def reduce_at(word, position):
        j, i = word[position:position+2]
        assert i < j
        terms = defaultdict(lambda: 0)
        for replacement, coefficient in rewrite((i, j)):
            new_word = word[:position] + replacement + word[position+2:]
            for normal_word, value in normal_form(new_word).items():
                terms[normal_word] += coefficient*value
        return {term: expand(value) for term, value in terms.items() if expand(value)}

    @lru_cache(None)
    def normal_form(word):
        for position, (left, right) in enumerate(zip(word, word[1:])):
            if left > right:
                return reduce_at(word, position)
        return {word: sympify(1)}

    return reduce_at, normal_form


def overlap_equations(coefficients, weights=(0, 1, 2, 3)):
    def weight(word):
        return sum(weights[i] for i in word)

    reduce_at, _ = normal_form_reductions(coefficients)
    equations = defaultdict(list)
    for triple in combinations(range(4), 3):
        word = triple[::-1]
        left, right = reduce_at(word, 0), reduce_at(word, 1)
        for normal_word in sorted(left.keys() | right.keys()):
            value = expand(left.get(normal_word, 0) - right.get(normal_word, 0))
            if value:
                equations[weight(word)-weight(normal_word)].append(value)

    # Trace equations at loss d are paired with overlaps at loss d+1.
    for i in range(4):
        contracted = defaultdict(lambda: 0)
        for j in range(4):
            if i == j:
                continue
            pair = tuple(sorted((i, j)))
            for a, b in SYMMETRIC_PAIRS:
                coefficient = (1 if j < i else -1)*coefficients[pair, a, b]
                if j == a:
                    contracted[b] += coefficient
                if j == b:
                    contracted[a] += coefficient
        for target, value in contracted.items():
            if expand(value):
                equations[weights[i]-weights[target]+1].append(expand(value))
    return equations


def check_lifts():
    for branch, leading in enumerate(LEADING):
        original = graph_coefficients(leading)
        substitutions = {}
        for loss in range(3, 7):
            coefficients = {key: value.subs(substitutions) for key, value in original.items()}
            equations = overlap_equations(coefficients)[loss]
            equations += [symbols(name) for name in GAUGES.get(loss, ())]
            unknowns = sorted(set().union(*(eq.free_symbols for eq in equations)), key=str)
            solution = linsolve(equations, unknowns)
            if branch == 1 and loss == 4:
                assert solution == EmptySet
                break
            expected = (-64,) if loss == 6 else (0,)*len(unknowns)
            assert len(unknowns) == {3: 7, 4: 5, 5: 2, 6: 1}[loss]
            assert list(solution) == [expected]
            substitutions.update(zip(unknowns, expected))
        else:
            coefficients = {key: value.subs(substitutions) for key, value in original.items()}
            assert not any(overlap_equations(coefficients).values())


if __name__ == "__main__":
    gauge_check()
    check_lifts()
    print("Arithmetic-weight cubic constraints leave exactly the rank-six corrected graph.")
