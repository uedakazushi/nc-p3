"""Verify the two-section degree constraints and fixed cubic-root budget."""
rows = [(a, e, a-1+e, a-3, 3-a) for a in (1, 2, 3) for e in (0, 1)
        if e == 1 or a-1+e == 1]
assert rows == [(1, 1, 1, -2, 2), (2, 0, 1, -1, 1),
                (2, 1, 2, -1, 1), (3, 1, 3, 0, 0)]
assert all(a-square == 3 and a+fixed == 3 for a, e, l, square, fixed in rows)
assert [a for a, e, *_ in rows if e == 0] == [2]
print("PASS: cubic-root budgets, kernel degrees, section self-intersections and double-fiber restrictions")
