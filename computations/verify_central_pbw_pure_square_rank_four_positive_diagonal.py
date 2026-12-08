"""Exclude positive-scalar diagonal limits at a pure-square rank-four node.

Run with SymPy, NumPy and pplpy installed.  No cache or certificate files are
written: exact PPL generators and exact rational-function ranks are recomputed.

The four regimes use the leading-coefficient table of
thm:central-pbw-support-zero-pure-square-rank-four-fiber, but the acting torus is
the full twelve-dimensional diagonal torus of SL(4)^4, and the primitive scalar
has strictly positive valuation.  Thus this is distinct from the c=0 GIT fiber.

The completeness and specialization arguments belong to the manuscript.  This
script checks maximal supports, their strictly feasible valuation witnesses,
and the quadratic/cubic obstruction on every coefficient component.  It does
not reduce arbitrary nondiagonal basis changes to diagonal ones.
"""

from collections import Counter
from itertools import product
from time import perf_counter

from ppl import C_Polyhedron, Linear_Expression, Variable
from sympy import I, QQ, sqrt, symbols, sympify

from verify_central_pbw_support_zero_pure_square_surface_group import CLASSES
from verify_central_pbw_pure_square_rank_four_generic_duals import (
    flattenings,
    tensor_blocks,
)


LABELS = {
    tuple((letter-position) % 4 for position, letter in enumerate(word)): label
    for word, label in CLASSES.items()
}
WORDS = tuple(LABELS)
ROW_MASKS = tuple(
    sum(1 << j for j, word in enumerate(WORDS) if word[position] == letter)
    for position, letter in product(range(4), repeat=2)
)


def concise(mask):
    """Every one-letter flattening row is nonzero (their supports are disjoint)."""
    return all(mask & row for row in ROW_MASKS)


def maximal(items):
    """Keep inclusion-maximal masks and one feasible witness for each."""
    result = {}
    for mask in sorted(items, key=lambda item: (item.bit_count(), item), reverse=True):
        if not any(mask & other == mask for other in result):
            result[mask] = items[mask]
    return result


def maximal_supports(regime):
    variables = [Variable(j) for j in range(16)]
    a, b, m, c = variables[12:]
    # a,b,m are A,B,M; c and the first twelve coordinates are twice the
    # primitive scalar valuation and twice the SL torus weights, respectively.
    heights = (a+b, 2*a, 2*(a+b), 2*b, 0, 2*m)
    weights = [Linear_Expression(
        heights[LABELS[word]] + c + sum(
            ((word[position] == letter) - (word[position] == 3))
            * variables[3*position+letter]
            for position in range(4) for letter in range(3)
        )
    ) for word in WORDS]
    if regime == "a_lt_b":
        equations, strict = [m == 2*a], [c, a, b-a]
    elif regime == "b_lt_a":
        equations, strict = [m == 2*b], [c, b, a-b]
    elif regime == "equal":
        equations, strict = [a == b, m == 2*a], [c, a]
    elif regime == "cancel":
        equations, strict = [a == b], [c, a, m-2*a]
    else:
        raise ValueError(regime)
    strict = [Linear_Expression(form) for form in strict]
    cone = C_Polyhedron(16, "universe")
    for constraint in equations + [form >= 0 for form in weights + strict]:
        cone.add_constraint(constraint)
    generators = list(cone.minimized_generators())
    assert not any(generator.is_line() for generator in generators)
    assert all(not generator.is_point() or all(
        generator.coefficient(v) == 0 for v in variables
    ) for generator in generators)
    rays = [generator for generator in generators if generator.is_ray()]
    coefficients = [tuple(int(form.coefficient(v)) for v in variables)
                    for form in weights]
    strict_coefficients = [tuple(int(form.coefficient(v)) for v in variables)
                           for form in strict]

    def evaluate(form, ray):
        return sum(x*y for x, y in zip(form, ray))

    # A point satisfying all strict inequalities is a nonnegative sum of rays.
    # For each strict form choose a summand on which it is positive.  The zero
    # support of their sum contains the original support.  Conversely every
    # sum below satisfies the strict conditions.  Taking maximal supports at
    # each stage preserves this covering property.
    witnesses = [{} for _ in strict]
    for generator in rays:
        ray = tuple(int(generator.coefficient(v)) for v in variables)
        mask = sum(1 << j for j, form in enumerate(coefficients)
                   if evaluate(form, ray) == 0)
        if not concise(mask):
            continue
        for index, form in enumerate(strict_coefficients):
            if evaluate(form, ray) > 0:
                witnesses[index].setdefault(mask, ray)
    witnesses = list(map(maximal, witnesses))
    current = witnesses[0]
    for right in witnesses[1:]:
        merged = {}
        for (left_mask, left_ray), (right_mask, right_ray) in product(
            current.items(), right.items()
        ):
            mask = left_mask & right_mask
            if concise(mask):
                merged.setdefault(mask, tuple(x+y for x, y in zip(left_ray, right_ray)))
        current = maximal(merged)
    for mask, ray in current.items():
        values = [evaluate(form, ray) for form in coefficients]
        assert all(value >= 0 for value in values)
        assert all(evaluate(form, ray) > 0 for form in strict_coefficients)
        assert mask == sum(1 << j for j, value in enumerate(values) if value == 0)
        assert ray[12] > 0 and ray[13] > 0
    return len(rays), current


def leading_coefficients(regime):
    u = symbols("u")
    if regime == "cancel":
        zeta = (1+I) / sqrt(2)
        field = QQ.algebraic_field(zeta).frac_field(u)
        # The four components h/d = zeta^(1,3,5,7) are the four embeddings
        # of Q(zeta_8), so the exact ranks cover all four simultaneously.
        values = (zeta, 1, 2*zeta**2, zeta**2, 1, u)
    else:
        field = QQ.frac_field(u)
        values = (u, 1, 2*u*u, u*u, 1,
                  {"a_lt_b": 1, "b_lt_a": u**4, "equal": 1+u**4}[regime])
    # A strict valuation witness has A>0.  Scaling the leading coefficients
    # along that witness is a diagonal change of the supported tensor, up to
    # a scalar; hence it normalizes d to 1 after a finite field extension.
    return field, tuple(field.from_sympy(sympify(value)) for value in values)


def obstructions(regime, supports):
    field, values = leading_coefficients(regime)
    counts = Counter()
    for mask in supports:
        tensor = {word: values[LABELS[word]] for index, word in enumerate(WORDS)
                  if mask >> index & 1}
        matrices = flattenings(tensor, field)
        ranks = tuple(matrix.rank() for matrix in matrices)
        assert max(ranks) <= 6
        if ranks != (6,)*4:
            counts["quadratic"] += 1
            continue
        spaces = [matrix.columnspace() for matrix in matrices]
        dimensions = tuple(
            48 - tensor_blocks(spaces[i], spaces[(i+1) % 4])[1].rank()
            for i in range(4)
        )
        assert min(dimensions) >= 4
        assert max(dimensions) > 4, (regime, mask, dimensions)
        counts["cubic"] += 1
    return counts


if __name__ == "__main__":
    assert len(WORDS) == 64
    assert {word for word in WORDS if LABELS[word] == 4} == {(j,)*4 for j in range(4)}
    # Distinct nonzero rows in a one-letter flattening have disjoint support.
    for position in range(4):
        assert len({word[:position]+word[position+1:] for word in WORDS}) == len(WORDS)
    expected = {
        "a_lt_b": (576, 864, 736, 128),
        "b_lt_a": (576, 864, 736, 128),
        "equal": (500, 560, 480, 80),
        "cancel": (545, 588, 416, 172),
    }
    total = Counter()
    for regime, answer in expected.items():
        started = perf_counter()
        rays, supports = maximal_supports(regime)
        counts = obstructions(regime, supports)
        assert (rays, len(supports), counts["quadratic"], counts["cubic"]) == answer
        total.update(counts)
        print(regime, {"rays": rays, "maximal supports": len(supports), **counts},
              f"{perf_counter()-started:.3f}s", flush=True)
    assert total == Counter(quadratic=2368, cubic=508)
    print("PASS: all 2876 maximal concise supports fail the finite Frobenius test.")
