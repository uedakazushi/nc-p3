"""Enumerate moving projection nets from a nonfinite quadruple vertex."""
from itertools import combinations_with_replacement

rows = []
for degree in range(2, 5):
    for weights in combinations_with_replacement(range(degree + 1), 8):
        if sum(weights) != 4 * degree - 8:
            continue
        square = degree**2 - sum(m * m for m in weights)
        if square >= 4:
            rows.append((degree, tuple(m for m in weights if m), square - 8, square - 4))
assert set(rows) == {
    (2, (), -4, 0),  # The complete pushdown has positive degree on the old line.
    (3, (1,)*4, -3, 1),
    (4, (1,)*8, 0, 4),
    (4, (1,)*6 + (2,), -2, 2),
    (4, (1,)*4 + (2,2), -4, 0),
}
print("Verified the four surviving moving nets and their residual base-point budgets.")

"""Check which predecessors may have constant old degree and the three residual nets."""
from itertools import combinations_with_replacement


def old_degrees(t, extra):
    """Degrees of old P on successive total input exceptionals over one support."""
    return [1] * (t + extra) + [0] * t


constant_chains = []
for t in range(4):
    for extra in range(3):
        degrees = old_degrees(t, extra)
        if len(degrees) <= 1:
            continue
        prior_degrees = [a - b for a, b in zip(degrees, degrees[1:])]
        if any(prior_degrees):
            assert t > 0 and prior_degrees[t + extra - 1] == 1
        else:
            constant_chains.append((t, extra))
assert constant_chains == [(0, 2)]

# L traverses both pure positions in both types. At the marked support of
# a three-centre line the last common exceptional is genuinely nonterminal.
for x in (2, 3):
    for t in range(4):
        for extra in range(3):
            if (x == 3) != (t > 0):
                continue
            marked_prefix = extra + x - 2
            common, n = t + extra, 2 * t + extra
            assert marked_prefix <= common
            if x == 3:
                assert 0 < common < n
            if (t, extra) == (0, 2):
                assert marked_prefix == n == 2

# Re-run the degree 3 and 4 direction-net intersection test after excluding W=0.
rows = set()
for d in (3, 4):
    for weights in combinations_with_replacement(range(d + 1), 8):
        if sum(weights) != 4*d - 8:
            continue
        square = d*d - sum(w*w for w in weights)
        if square >= 4 and square != 8:
            rows.add((d, tuple(w for w in weights if w), square - 4))
assert rows == {(4, (1,)*6 + (2,), 2), (4, (1,)*4 + (2,2), 0),
                (3, (1,)*4, 1)}
print('Only the pure pair has no old-positive prior. Three projection nets remain.')
