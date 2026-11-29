"""Enumerate the cone-vertex base budgets and check the displayed table itself."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import re


def multiplicity_profiles(degree):
    input_max = 3 if degree == 6 else 4
    options = [(m, n) for m in range(input_max + 1) for n in range(3) if m or n]

    @lru_cache(None)
    def fill(start, input_square, kernel_square, mixed):
        if input_square == kernel_square == mixed == 0:
            return [()]
        profiles = []
        for index in range(start, len(options)):
            m, n = options[index]
            left = input_square - m*m, kernel_square - n*n, mixed - m*n
            if min(left) >= 0:
                for tail in fill(index, *left):
                    profiles.append(((m, n),) + tail)
        return profiles

    return fill(0, degree**2 - 8, 12, 4*degree - 7)


def admits_curve_membership(profile, conic_sum, line_sum):
    @lru_cache(None)
    def assign(index, cm, bm, cn, bn, common):
        if min(cm, bm, cn, bn, common) < 0:
            return False
        if index == len(profile):
            return cm == bm == cn == bn == 0
        m, n = profile[index]
        for conic in (0, 1):
            for line in (0, 1):
                overlap = conic * line
                if n == 2 and not overlap:
                    continue
                if assign(index + 1, cm-conic*m, bm-line*m, cn-conic*n,
                          bn-line*n, common-overlap):
                    return True
        return False

    return assign(0, conic_sum, line_sum, 8, 4, 2)


actual = set()
for d, cm, bm in ((5, 9, 4), (6, 11, 6)):
    for profile in multiplicity_profiles(d):
        genus = (d-1)*(d-2)//2 - sum(m*(m-1)//2 for m,n in profile)
        if not 0 <= genus <= (3 if d == 5 else 4):
            continue
        if d == 5:
            assert genus >= 2
        if admits_curve_membership(profile, cm, bm):
            actual.add((d, genus, profile))
paper = Path(__file__).resolve().parents[1] / "sections/sectional_seventeen_quartic_vertex_base_profiles.tex"
table = paper.read_text().split(r"\hline", 1)[1].split(r"\end{array}", 1)[0]
printed = set()
for d, genus, row in re.findall(r"([56])&([0-4])&(.+?)\\\\", table, re.S):
    for pattern in row.split(";"):
        profile = []
        for m,n,count in re.findall(r"(\d)(\d)(?:\^(\d+))?", pattern):
            profile.extend([(int(m), int(n))] * int(count or 1))
        printed.add((int(d), int(genus), tuple(sorted(profile))))
assert printed == actual
assert Counter(d for d,g,p in actual) == {5: 5, 6: 6}
print("PASS: exactly five moving quintic profiles and six sextic profiles in the manuscript")
