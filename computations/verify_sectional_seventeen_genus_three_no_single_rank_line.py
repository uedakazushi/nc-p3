"""Count possible contracted values on the defect line when two off-line ones are required."""

from collections import Counter
from itertools import combinations, product

import sympy as sp

from verify_sectional_seventeen_genus_three_exceptional_marks import off_line_components
from verify_sectional_seventeen_genus_three_triple_root import chain_profiles, overlap


def contraction_components(sizes, lines):
    parts = [{("chain", j)} for j, size in enumerate(sizes) if size >= 2]
    parts.extend({("line", i)} for i in range(len(lines)))

    def join(a, b):
        left = next(group for group in parts if a in group)
        right = next(group for group in parts if b in group)
        if left is not right:
            left.update(right)
            parts.remove(right)

    for i, line in enumerate(lines):
        for j, length in enumerate(line):
            if 0 < length < sizes[j]:
                join(("line", i), ("chain", j))
        for k, earlier in enumerate(lines[:i]):
            if overlap(line, earlier) == 0:
                join(("line", i), ("line", k))
    return parts


def count():
    counts = Counter()
    for profile in chain_profiles(5, 3):
        sizes = tuple(a+b for a, b in profile)
        old = tuple(a for a, b in profile)
        lines = [p for p in product(*(range(n+1) for n in sizes))
                 if sum(p) in (3, 4) and overlap(p, old) <= 3]
        for root in lines:
            if overlap(root, old) != 3:
                continue
            ends = [b-a+t for (a, b), t in zip(profile, root)]
            if any(d < 0 or (b == 0 and d) for d, (_, b) in zip(ends, profile)):
                continue
            cusp = sum(root) == 4
            candidates = [v for v in lines if sum(v) == 4 and v != root and overlap(v, root) <= 1]
            for number in range(3-int(cusp)):
                for extra in combinations(candidates, number):
                    if number == 2 and overlap(*extra) > 1:
                        continue
                    contracted = ((root,) if cusp else ()) + extra
                    if off_line_components(profile, root, contracted, ends) != 2:
                        continue
                    off_mixed = {j for j, ((a, b), t, end) in enumerate(zip(profile, root, ends))
                                 if a and b and t == 0 and end == 0}
                    assert len(off_mixed) == 2 and all(profile[j] == (1, 1) for j in off_mixed)
                    excluded = {("chain", j) for j, (a, b) in enumerate(profile)
                                if j in off_mixed or (b == 0 and a >= 2)}
                    parts = contraction_components(sizes, contracted)
                    bound = sum(not (part & excluded) for part in parts)
                    counts[cusp, bound] += 1
    return counts


def verify_vertex_jet():
    # Use p as first basis vector; the linear Schur block is t times a form
    # on the remaining two coordinates. Only the p,p quadratic can enter order four.
    e, t, u, v, c, a, b, f = sp.symbols("e t u v c a b f")
    lower = sp.Matrix([[0, 0, 0], [0, a, b], [0, b, f]])
    d, g, h, j, k = sp.symbols("d g h j k")
    quadratic = sp.Matrix([[c*u*v, d, g], [d, h, j], [g, j, k]])
    matrix = e*t*lower+e**2*quadratic
    determinant = sp.Poly(matrix.det(), e)
    assert determinant.nth(3) == 0
    assert sp.expand(determinant.nth(4)-t**2*(a*f-b**2)*c*u*v) == 0
    # The two distinct output lines in one plane have a common annihilator.
    axes = sp.eye(4)[:, :3]
    assert len(axes.T.nullspace()) == 1 and len(axes[:, :2].T.nullspace()) == 2


if __name__ == "__main__":
    verify_vertex_jet()
    counts = count()
    assert max(bound for _, bound in counts) == 2
    assert [counts[False, b] for b in range(3)] == [21, 55, 44]
    assert [counts[True, b] for b in range(3)] == [0, 18, 36]
    print("PASS: all 120 nodal and 54 cuspidal candidates leave at most two on-line contractions")
