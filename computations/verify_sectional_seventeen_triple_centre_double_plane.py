"""Check the cluster restrictions defining the double-plane projection."""

from itertools import product

for length in (2, 3, 4):
    orders_d = [1]*(length-2)+[0, 0]
    assert sum(orders_d) == length-2
    for orders in product(range(4), repeat=length):
        if any(a < b for a, b in zip(orders, orders[1:])):
            continue
        passes_tail = sum(orders[:-1]) >= 1 and sum(orders) >= 2
        tangent_condition = orders[0] >= 2 or min(orders[:2]) >= 1
        assert passes_tail == tangent_condition
    # Discrepancy between the two exceptional representatives of the same system.
    basis = [int(i < 2)-int(i >= length-2) for i in range(length)]
    assert all(sum(basis[:i]) >= 0 for i in range(1, length+1))
    assert sum(basis) == 0
assert 4-1-1 == 2
assert 1+(8+1-4) == 6
print("All three tails unload to the tangent vector at o; moving square two and six sections")
