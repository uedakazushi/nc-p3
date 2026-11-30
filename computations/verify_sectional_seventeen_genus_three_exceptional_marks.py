"""Incidences between contracted curves in the genus-three plane model."""
from collections import Counter
from itertools import combinations, product

from verify_sectional_seventeen_genus_three_triple_root import chain_profiles, overlap


def off_line_components(profile, root, contracted, ends):
    """A component meeting the conductor has its contracted value on R."""
    sizes = tuple(old + new for old, new in profile)
    on_line = "R"
    nodes = {on_line}
    needed = set()
    mixed_outside_root = set()
    edges = []
    cusp = sum(root) == 4
    for j, (old, new) in enumerate(profile):
        if sizes[j] == 1:
            continue
        nodes.add(j)
        if old and new:
            needed.add(j)
            if root[j] == 0:
                mixed_outside_root.add(j)
        if ends[j] or (not cusp and 0 < root[j] < sizes[j]):
            edges.append((j, on_line))

    for i, line in enumerate(contracted):
        key = ("line", i)
        nodes.add(key)
        needed.add(key)
        if (cusp and line == root) or (not cusp and overlap(line, root) == 0):
            edges.append((key, on_line))
        for j, prefix in enumerate(line):
            if 0 < prefix < sizes[j]:
                edges.append((key, j))
            if prefix == sizes[j] and ends[j]:
                edges.append((key, on_line))
        for k, earlier in enumerate(contracted[:i]):
            if overlap(line, earlier) == 0:
                edges.append((key, ("line", k)))

    components = [{node} for node in nodes]
    for first, second in edges:
        left = next(part for part in components if first in part)
        right = next(part for part in components if second in part)
        if left is not right:
            left.update(right)
            components.remove(right)
    outside = [part for part in components if on_line not in part and part & needed]
    assert all(part & mixed_outside_root for part in outside)
    return len(outside)


def count_bounds():
    totals = Counter()
    for profile in chain_profiles(5, 3):
        sizes = tuple(a + b for a, b in profile)
        old = tuple(a for a, b in profile)
        prefixes = product(*(range(size + 1) for size in sizes))
        lines = [line for line in prefixes
                 if sum(line) in (3, 4) and overlap(line, old) <= 3]
        for root in lines:
            if overlap(root, old) != 3:
                continue
            ends = [new - old + t for (old, new), t in zip(profile, root)]
            if any(d < 0 or (not new and d) for d, (_, new) in zip(ends, profile)):
                continue
            cusp = sum(root) == 4
            others = [line for line in lines if sum(line) == 4
                      and line != root and overlap(line, root) <= 1]
            for count in range(3 - int(cusp)):
                for extra in combinations(others, count):
                    if count == 2 and overlap(*extra) > 1:
                        continue
                    contracted = ((root,) if cusp else ()) + extra
                    bound = off_line_components(profile, root, contracted, ends)
                    totals[cusp, bound] += 1
    return totals


if __name__ == "__main__":
    counts = count_bounds()
    assert [counts[False, b] for b in range(3)] == [102, 124, 120]
    assert [counts[True, b] for b in range(3)] == [21, 68, 54]
    assert all(b <= 2 for cusp, b in counts)
    print("PASS: nonfinite and descent-exceptional values come from off-root mixed chains")
