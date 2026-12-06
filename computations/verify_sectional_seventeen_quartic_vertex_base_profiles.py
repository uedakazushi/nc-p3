"""Enumerate the cone-vertex base budgets and check the displayed table itself."""
from collections import Counter
from pathlib import Path
import re


from sectional_vertex_profiles import (
    multiplicity_profiles, admits_curve_membership, vertex_profiles,
)

actual = vertex_profiles()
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
