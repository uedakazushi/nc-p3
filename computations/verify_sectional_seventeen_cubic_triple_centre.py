"""Check the exceptional-cluster budgets and the line pairs of the quartic del Pezzo."""

from itertools import combinations, product


def surviving_multiplicities():
    survivors = set()
    for centre_order in range(4):
        for contracted in (False, True):
            if centre_order-3+int(contracted) < 0:
                continue
            for simple_count in range(3):
                if contracted and simple_count != 2:
                    continue
                for orders in product(range(4), repeat=simple_count):
                    if contracted and sum(orders) > centre_order:
                        continue
                    if 2*(centre_order-3)+sum(n-1 for n in orders) == 0:
                        survivors.add(centre_order)
    return survivors


assert surviving_multiplicities() == {3}
for length in (2, 3, 4):
    prefixes = [i for i in range(length+1) if i == length-2]
    assert prefixes == [length-2]


def intersection(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))


anticanonical = (3, -1, -1, -1, -1, -1)
lines = [(0, *[int(i == j) for j in range(5)]) for i in range(5)]
lines += [(1, *[-int(i in pair) for i in range(5)]) for pair in combinations(range(5), 2)]
lines.append((2, -1, -1, -1, -1, -1))
meeting = [(a, b) for a, b in combinations(lines, 2) if intersection(a, b) == 1]
assert len(meeting) == 40
for a, b in meeting:
    residual = tuple(x-y-z for x, y, z in zip(anticanonical, a, b))
    assert intersection(residual, residual) == 0
    assert intersection(residual, anticanonical) == 2
    assert intersection(residual, a) == intersection(residual, b) == 1
print("Only a triple centre survives; 40 incident line pairs and residual pencils verified")
