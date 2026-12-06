#!/usr/bin/env python3
"""Apply joint support and tangent cuts to the exact one- and two-plane orbits."""

from collections import Counter

from verify_fourteen_five_cycle_at_most_two_planes import candidates
from verify_fourteen_five_cycle_row_patterns import vertex_rows
from verify_fourteen_five_cycle_three_plane_joint import passes_joint_test


def main():
    rows = tuple(vertex_rows(i) for i in range(5))
    orbits = {(pattern, preserved) for pattern, preserved in candidates()
              if len(preserved) == 2 or (len(preserved) == 1 and any(pattern))}
    assert Counter(len(preserved) for _, preserved in orbits) == {1: 5, 2: 30}
    for pattern, preserved in sorted(orbits):
        missing = tuple(i for i in range(5) if i not in preserved)
        passed = passes_joint_test(pattern, missing, rows, scheme_cuts=True, refine=True)
        assert not passed, (pattern, preserved)
        print("".join(map(str, pattern)), *preserved, "excluded")


if __name__ == "__main__":
    main()
