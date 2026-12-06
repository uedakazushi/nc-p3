#!/usr/bin/env python3
"""Apply common multiplier constraints to all extra and used marks at once."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product

from sympy import Matrix, expand, linear_eq_to_matrix, nan, prod, resultant, symbols, together, zoo

from verify_fourteen_five_cycle_four_invariant_planes import reflected_edge
from verify_fourteen_five_cycle_invariant_planes import balance_equations
from verify_fourteen_five_cycle_row_patterns import (
    A, B, C, LAMBDA, VARIABLES, pattern_kernel, reflect, vertex_rows,
)
from verify_fourteen_five_cycle_second_jet import excludes, excludes_triple_jet, mark_conditions
from verify_fourteen_five_cycle_three_invariant_planes import adjacent
from verify_fourteen_five_cycle_three_plane_placement import (
    ANCHORS, CHORDS, CUTS, INDICES, PATHS, large_support_conditions, local_bound,
    placement_candidates, used_supports,
)


def numerator(expression):
    return expand(together(expression).as_numer_denom()[0])


def four_support_equations(support, values, balance, active):
    missing = next(iter(INDICES - support))
    b0, b2, b3 = [values[B[(missing + i) % 5]] for i in (0, 2, 3)]
    lam2, lam3, lam4 = [values[LAMBDA[(missing + i) % 5]] for i in (2, 3, 4)]
    a2, c3, a3, c2 = [balance[2 * ((missing + i) % 5) + j]
                      for i, j in ((2, 0), (3, 1), (3, 0), (2, 1))]
    has_a2, has_c3 = [active[2 * ((missing + i) % 5) + j] for i, j in ((2, 0), (3, 1))]
    product23 = b2 * b3
    difference = expand(product23 - lam2 * lam4)
    if not has_a2 and not has_c3:
        return [difference], []

    ratio = symbols("ratio_x")
    if has_a2:
        q_num, q_den = ratio - lam2, a2
    else:
        q_num, q_den = c3 * ratio, product23 - lam4 * ratio
    quadratic = (ratio - lam2) * (product23 - lam4 * ratio) - a2 * c3 * ratio
    u = c2 * q_num - a3 * q_den
    v = b0 * a3 * (q_den + q_num) + (product23 - b0 * lam3) * q_num
    n = b3 * ((b0 - ratio) * q_den + (b0 - b2) * q_num)
    compatibility = u * n - q_den * (ratio - b3) * v
    if has_a2 and has_c3:
        return [resultant(quadratic, compatibility, ratio)], []
    fixed_ratio = product23 / lam4 if has_a2 else lam2
    return [numerator(compatibility.subs(ratio, fixed_ratio))], [difference]


def fixed_adjacent_ratios(values, balance, active):
    b = [values[key] for key in B]
    difference = [
        b[i] * b[(i - 1) % 5] - values[LAMBDA[i]] * b[(i + 2) % 5] for i in range(5)
    ]
    known = {}
    for i in range(5):
        j = (i - 1) % 5
        has_a, has_c = active[2 * i], active[2 * j + 1]
        if has_a and not has_c:
            known[i] = difference[i] / (b[(i + 2) % 5] * balance[2 * i])
        elif has_c and not has_a:
            known[(i - 2) % 5] = balance[2 * j + 1] * b[(i + 2) % 5] / difference[i]
    return known


def full_support_sum_equations(values, balance, active):
    known = fixed_adjacent_ratios(values, balance, active)
    if len(known) < 3 or any(r.has(zoo, nan) for r in known.values()):
        return []
    b = [values[key] for key in B]
    square = b[4] * b[0] * b[1] / (b[2] * b[3])
    ratios = [1, b[0] * b[1] / (b[3] * square), b[1] / square, b[2] * b[3] / (b[0] * b[1]), b[3] / b[1]]
    components = []
    for i in range(5):
        if (i - 1) % 5 in known:
            continue
        j, multiplier = i, 1
        source_sum, target_sum = 1, ratios[i]
        while j in known:
            multiplier *= known[j]
            j = (j + 1) % 5
            source_sum += multiplier
            target_sum += ratios[j] * multiplier
        components.append((source_sum, target_sum))
    if len(components) == 1:
        return [numerator(eq) for eq in components[0]]
    (a, b), (c, d) = components
    return [numerator(a * d - b * c)]


def full_support_matrix(values, balance, active):
    b=[values[key] for key in B]
    k=[b[i]*b[(i-1)%5]-values[LAMBDA[i]]*b[(i+2)%5] for i in range(5)]
    known = fixed_adjacent_ratios(values, balance, active)
    mixed = [i for i in range(5) if active[2*i] and active[2*((i-1)%5)+1]]
    if any(r.has(zoo,nan) for r in known.values()):
        return None
    z=b[4]*b[0]*b[1]/(b[2]*b[3])
    ratios=[1,b[0]*b[1]/(b[3]*z),b[1]/z,b[2]*b[3]/(b[0]*b[1]),b[3]/b[1]]
    groups = []
    factors = {}
    for i in range(5):
        if (i-1)%5 in known:
            continue
        group = [i]
        factors[i] = 1
        while group[-1] in known:
            j = group[-1]
            group.append((j+1)%5)
            factors[group[-1]] = factors[j] * known[j]
        groups.append(group)
    rows=[[sum(factors[i] for i in group) for group in groups],
          [sum(factors[i]*ratios[i] for i in group) for group in groups]]
    for i in mixed:
        j=(i-1)%5
        if j not in known:
            continue
        coefficients={i:k[i]/b[(i+2)%5],
                      (i+1)%5:-balance[2*i],(i-2)%5:-balance[2*j+1]*known[j]}
        rows.append([sum(factors[h]*coefficients.get(h,0) for h in group) for group in groups])
    return Matrix(rows)

def minors(matrix, rank, columns):
    return [numerator(matrix.extract(rs,cs).det())
            for rs in combinations(range(matrix.rows),rank)
            for cs in combinations(columns,rank)]

def full_support_rank_options(matrix, count, imposed, localized):
    if matrix is None:
        return []
    n = matrix.cols
    # Four distinct marks need a plane; two or three need a line.
    minimum_dimension = 3 if count == 4 else 2 if count >= 2 else 1
    options = []
    for rank in range(min(matrix.rows, n - minimum_dimension) + 1):
        equal = minors(matrix, rank + 1, range(n))
        if excludes(imposed + equal, localized):
            continue
        if rank and any(all(excludes(imposed + equal, localized + [minor])
                            for minor in minors(matrix, rank, [i for i in range(n) if i != j]))
                        for j in range(n)):
            continue
        options.append(equal)
    return options

def slot_conditions(support, count, values, balance, active, imposed, localized, *, refine):
    if len(support) == 3:
        weights = (
            [values[B[i]] for i, pair in enumerate(CHORDS) if pair <= support]
            + [values[LAMBDA[i]] for i, pair in enumerate(ANCHORS) if pair <= support]
        )
        choices = [([expand(w - weights[0]) for w in weights[1:]], [])]
        if count == 1:
            choices.append(([], [expand(a - b) for a, b in combinations(weights, 2)]))
        return choices

    equations, units, fixed = large_support_conditions(support, values, balance, active)
    if len(support) == 5:
        if len(fixed) == 5:
            if count != 1:
                return []
            known = fixed_adjacent_ratios(values, balance, active)
            if any(r.has(zoo, nan) for r in known.values()):
                return []
            return [(equations + [numerator(prod(known.values()) - 1)], units)]
        if refine:
            matrix = full_support_matrix(values, balance, active)
            options = full_support_rank_options(matrix, count, imposed + equations, localized + units)
            return [(equations + equalities, units) for equalities in options]
        singleton = any(i not in fixed and (i - 1) % 5 not in fixed for i in INDICES)
        if (len(fixed) == 4 or (len(fixed) == 3 and singleton)) and count > 1:
            return []
        if len(fixed) >= 2 and count > 3:
            return []
        return [(equations + full_support_sum_equations(values, balance, active), units)]

    position_equations, position_units = four_support_equations(support, values, balance, active)
    return [(equations + position_equations, units + position_units)]


def used_conditions(old, pattern, missing, values):
    equations, units = [], []
    for i, support in enumerate(old):
        j = (i + 1) % 5
        left, right = values[LAMBDA[i]], values[LAMBDA[j]]
        if support == CHORDS[i] and i in missing:
            equations.append(expand((left + 2 * values[A[i]]) * (right + 2 * values[C[i]]) - values[B[i]]**2))
        elif support != CHORDS[i] and i not in missing and pattern[j] & 2 and pattern[i] & 1:
            units.append(expand(left - right))
    return equations, units


def coefficient_branches(pattern, missing, rows):
    kernel, nonzero = pattern_kernel(pattern, rows)
    parameters = symbols(f"z:{kernel.rows}")
    generic = dict(zip(VARIABLES, Matrix(1, kernel.rows, parameters) * kernel))
    base_balance = balance_equations(generic)
    masks = ((False, True), (True, False), (True, True))
    for choices in product(masks, repeat=len(missing)):
        active = [False] * 10
        for i, flags in zip(missing, choices):
            active[2 * i:2 * i + 2] = flags
        matrix, _ = linear_eq_to_matrix(
            [eq for eq, flag in zip(base_balance, active) if not flag], parameters
        )
        basis = matrix.nullspace()
        if not basis:
            continue
        reduced = Matrix.hstack(*basis).T * kernel
        values = dict(zip(VARIABLES, Matrix(1, reduced.rows, symbols(f"w:{reduced.rows}")) * reduced))
        imposed, units = mark_conditions(values, nonzero)
        balance = balance_equations(values)
        localized = units + [eq for eq, flag in zip(balance, active) if flag]
        if not (excludes(imposed, localized) or excludes_triple_jet(pattern[0], values, imposed, localized)):
            yield values, balance, active, imposed, localized


def whole_factor_zeros(support, values, imposed, localized):
    zeros = set()
    for m in INDICES - support:
        weights = [
            values[B[i]] for i, pair in enumerate(CHORDS) if m in pair and pair - {m} <= support
        ]
        if len(weights) == 2 and excludes(imposed + [expand(weights[0] - weights[1])], localized):
            zeros.add(m)
    return zeros


def anchor_cut_loads(values, imposed, localized):
    forced_zero = [whole_factor_zeros(support, values, imposed, localized) for support in ANCHORS]
    return tangent_cut_loads(forced_zero, [set() for _ in ANCHORS])


def tangent_rows(j, values, balance):
    support = ANCHORS[j]
    others = sorted(INDICES - support)
    x = dict(zip(others, symbols("v:3")))
    x[j] = 0
    x[(j - 1) % 5] = -sum(x.values())
    reduced = {i: 1 if i == j else -1 if i == (j - 1) % 5 else 0 for i in INDICES}

    def derivative(pair, vector):
        a, b = sorted(pair)
        return reduced[a] * vector[b] + reduced[b] * vector[a]

    z = {}
    for i in others:
        edge = next(k for k, chord in enumerate(CHORDS) if i in chord and chord - {i} <= support)
        z[i] = values[B[edge]] * x[i]
    total = -sum(z.values())
    difference = (
        values[LAMBDA[j]] * derivative(ANCHORS[j], x)
        + balance[2 * j] * derivative(CHORDS[j], x)
        + balance[2 * ((j - 1) % 5) + 1] * derivative(CHORDS[(j - 1) % 5], x)
    )
    z[(j - 1) % 5] = (total + difference) / 2
    z[j] = (total - difference) / 2
    equations = []
    for i in range(5):
        previous = (i - 1) % 5
        equations.extend([
            derivative(CHORDS[i], z) - values[B[i]] * derivative(CHORDS[i], x),
            derivative(ANCHORS[i], z) - values[LAMBDA[i]] * derivative(ANCHORS[i], x)
            - balance[2 * i] * derivative(CHORDS[i], x)
            - balance[2 * previous + 1] * derivative(CHORDS[previous], x),
        ])
    return x, [expand(eq) for eq in equations]


def tangent_constraints(values, balance, imposed, localized):
    entire, tangents = [], []
    for j, support in enumerate(ANCHORS):
        forced = whole_factor_zeros(support, values, imposed, localized)
        entire.append(forced)
        x, equations = tangent_rows(j, values, balance)
        tangents.append(forced | {
            m for m in INDICES - support - forced
            if excludes(imposed + [expand(eq.subs(x[m], 1)) for eq in equations], localized)
        })
    return entire, tangents


def tangent_cut_loads(entire, tangents):
    loads = {}
    for cut, _ in CUTS:
        absent = INDICES - cut
        load = 0
        for j, support in enumerate(ANCHORS):
            if support <= cut:
                if absent <= entire[j]:
                    load += 3 if j == 0 else 2
                elif absent <= tangents[j]:
                    load += 2
                else:
                    load += 1
        loads[cut] = load
    return loads


def product_needs(entire, tangents):
    needs = {}
    for pair in (*ANCHORS, *CHORDS):
        upper = 0
        for j, support in enumerate(ANCHORS):
            if pair & entire[j]:
                continue
            missing = pair - support
            order = len(missing) + len(missing & tangents[j])
            upper += max(0, (3 if j == 0 else 2) - order)
        needs[pair] = 6 - upper
    return needs


def passes_joint_test(pattern, missing, rows, *, scheme_cuts=False, refine=False):
    if pattern[0] == 2:
        pattern = reflect(pattern)
        missing = tuple(sorted(map(reflected_edge, missing)))
    slots = [s for s in (*PATHS, *(INDICES - {i} for i in INDICES), INDICES) if set(missing) <= s]
    for values, balance, active, imposed, localized in coefficient_branches(pattern, missing, rows):
        needs = {
            q: 6 - sum(local_bound(q, j, 3 if j == 0 else 2, values, imposed, localized) for j in range(5))
            for q in CHORDS
        }
        existing = used_supports(pattern, missing, values, imposed, localized)
        if refine:
            entire, tangents = tangent_constraints(values, balance, imposed, localized)
            if any(len(zeros) == 3 for zeros in tangents):
                continue
            cut_loads = tangent_cut_loads(entire, tangents)
            for pair, need in product_needs(entire, tangents).items():
                needs[pair] = max(need, needs.get(pair, 0))
        elif scheme_cuts:
            cut_loads = anchor_cut_loads(values, imposed, localized)
        else:
            cut_loads = {cut: sum(support <= cut for support in ANCHORS) for cut, _ in CUTS}
        variants = {}
        for support in slots:
            for count in range(1, 3 if len(support) == 3 else 5):
                variants[support, count] = [
                    (eq, nz) for eq, nz in slot_conditions(
                        support, count, values, balance, active, imposed, localized, refine=refine
                    )
                    if not excludes(imposed + eq, localized + nz)
                ]
        for new in combinations_with_replacement([s for s in slots if variants[s, 1]], 4):
            counts = Counter(new)
            if any(not variants.get((s, n)) for s, n in counts.items()):
                continue
            viable_old = []
            for old in product(*existing):
                simple = (*old, *new)
                if any(cut_loads[cut] + sum(support <= cut for support in simple) > bound for cut, bound in CUTS):
                    continue
                if any(sum(q <= support for support in simple) < need for q, need in needs.items()):
                    continue
                viable_old.append(used_conditions(old, pattern, missing, values))
            for choices in product(*(variants[s, n] for s, n in counts.items())):
                extra_eq = [eq for equations, _ in choices for eq in equations]
                extra_nz = [nz for _, units in choices for nz in units]
                for old_eq, old_nz in viable_old:
                    if not excludes(imposed + extra_eq + old_eq, localized + extra_nz + old_nz):
                        return True
    return False


def main():
    rows = tuple(vertex_rows(i) for i in range(5))
    initial = placement_candidates()
    remaining = Counter()
    scheme_remaining = Counter()
    refined_remaining = set()
    for pattern, missing in sorted(initial):
        passed = passes_joint_test(pattern, missing, rows)
        if passed:
            group = pattern[0].bit_count(), adjacent(missing)
            remaining[group] += 1
            if passes_joint_test(pattern, missing, rows, scheme_cuts=True):
                scheme_remaining[group] += 1
                if passes_joint_test(pattern, missing, rows, scheme_cuts=True, refine=True):
                    refined_remaining.add(("".join(map(str, pattern)), *missing))
                    outcome = "remaining"
                else:
                    outcome = "excluded by tangent cuts"
            else:
                outcome = "excluded by scheme cuts"
        else:
            outcome = "excluded by joint coefficients"
        print("".join(map(str, pattern)), *missing, outcome)
    assert len(initial) == 31
    assert [remaining[i, True] for i in range(3)] == [3, 3, 2]
    assert [remaining[i, False] for i in range(3)] == [3, 3, 2]
    assert [scheme_remaining[i, True] for i in range(3)] == [2, 2, 2]
    assert [scheme_remaining[i, False] for i in range(3)] == [2, 3, 1]
    assert refined_remaining == {("00102", 2, 3), ("10200", 0, 1)}
    print("total", len(initial), sum(remaining.values()), sum(scheme_remaining.values()), len(refined_remaining))
    print("after tangent cuts", *sorted(refined_remaining))
    print("adjacent after scheme cuts", *(scheme_remaining[i, True] for i in range(3)))
    print("nonadjacent after scheme cuts", *(scheme_remaining[i, False] for i in range(3)))


if __name__ == "__main__":
    main()
