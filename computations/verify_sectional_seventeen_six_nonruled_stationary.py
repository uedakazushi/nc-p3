"""Check the direction-root and Veronese vertex section multiplicities."""
assert [(r2, base) for r2 in (-2, -4) for base in range(5)
        if 4+r2-base == 1] == [(-2, 1)]
weights = [(degree, direction, vertex) for degree in (1, 2) for direction in (1, 2)
           for vertex in (1, 2) if degree*direction == 1 and degree*vertex == 2]
assert weights == [(1, 1, 2)]
assert [t for t in range(3) if 2*t <= 1] == [0]
print("PASS: the unique horizontal section has coefficients one and two, and input degree one")
