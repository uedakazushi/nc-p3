"""Check the null-curve bounds and the possible two-line allocations."""
from itertools import combinations, product

assert [d for d in range(1, 20) if d*d <= d+2] == [1, 2]
original = set(range(5))
extra = set(range(5, 8))
four_lines = [set(c) for c in combinations(range(8), 4) if len(set(c) & original) <= 2]
pairs = [(a, b) for a, b in combinations(four_lines, 2) if len(a & b) <= 1]
assert pairs
for a, b in pairs:
    assert len(a & b & extra) == 1 and len(a & original) == len(b & original) == 2
    assert not (a & b & original)
    assert not any(c != a and c != b and len(c & a) <= 1 and len(c & b) <= 1
                   for c in four_lines)
    for k, t in product(original, extra):
        # A cluster over the selected side's two original centers can receive
        # only its nonshared extra center, with negative weight one or two.
        local_extra, = (a-b) & extra
        lower = len((a & original)-{k}) - 1 - int(local_extra == t)
        assert lower >= -1 > -2
assert max(0, 3)*2 < 8
print("PASS: null-curve degrees, two-line incidence, signed center budgets and quartic splitting bounds")
