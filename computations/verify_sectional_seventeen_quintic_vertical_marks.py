"""Bound the number of marked exceptional curves in the eleven plane profiles."""
from itertools import combinations
from pathlib import Path
import re


def unpack(pattern):
    centers = []
    for m, n, count in re.findall(r"(\d)(\d)(?:\^(\d+))?", pattern):
        centers.extend([(int(m), int(n))] * int(count or "1"))
    return tuple(sorted(centers))


def positive_children(centers, parent):
    m, n = centers[parent]
    eligible = [j for j, (a, b) in enumerate(centers)
                if j != parent and 0 < a <= m and b < n]
    for size in range(min(m, len(eligible)) + 1):
        for children in combinations(eligible, size):
            if (sum(centers[j][0] for j in children) == m
                    and sum(centers[j][1] for j in children) < n):
                yield children


def compatible(choices):
    parents = {}
    for parent, children in choices.items():
        for child in children:
            parents.setdefault(child, []).append(parent)
    for group in parents.values():
        if len(group) > 2:
            return False
        if len(group) == 2:
            first, second = group
            if first not in choices[second] and second not in choices[first]:
                return False
    return True


def selections(centers):
    options = [list(positive_children(centers, j)) for j in range(len(centers))]

    def visit(j, choices):
        if j == len(centers):
            yield choices
            return
        yield from visit(j + 1, choices)
        for children in options[j]:
            added = {**choices, j: children}
            if compatible(added):
                yield from visit(j + 1, added)

    return visit(0, {})


sections = Path(__file__).resolve().parents[1] / "sections"
prior = (sections / "sectional_seventeen_quartic_gorenstein_defect.tex").read_text()
table = prior.split(r"g&\text{重複度型}")[1].split(r"\end{array}")[0]
known = {unpack(pattern) for _, row in re.findall(r"([0-4])&(.+?)\\\\", table, re.S)
         for pattern in row.split(";")}
current = (sections / "sectional_seventeen_quintic_vertical_marks.tex").read_text()
bounds = current.split(r"\begin{array}{l|r@{\qquad}l|r}")[1].split(r"\end{array}")[0]
reported = {unpack(pattern): int(value)
            for pattern, value in re.findall(r"([0-9^,\\]+)&([0-4])", bounds)}
assert len(known) == 11 and known == reported.keys()

for profile in sorted(known):
    assert sum((m-n)**2 for m, n in profile) == 3
    largest = 0
    for choices in selections(profile):
        largest = max(largest, len(choices))
        if len(choices) < 4:
            continue
        assert sorted(profile[j] for j in choices) == [(1,1), (1,1), (2,2), (2,2)]
        for parent, children in choices.items():
            kinds = sorted(profile[j] for j in children)
            if profile[parent] == (1,1):
                assert kinds == [(1,0)]
                continue
            assert kinds in ([(2,1)], [(1,0),(1,1)])
            if len(kinds) == 2:
                simple = next(j for j in children if profile[j] == (1,1))
                extra = next(j for j in children if profile[j] == (1,0))
                assert simple in choices and extra in choices[simple]
            assert profile[parent][1] - sum(n for _, n in kinds) == 1
    assert largest == reported[profile]

assert [p for p in known if reported[p] == 4] == [unpack("10^2 11^3 21 22^2")]
print("PASS: eleven exceptional-curve bounds and every four-parent proximity configuration")
