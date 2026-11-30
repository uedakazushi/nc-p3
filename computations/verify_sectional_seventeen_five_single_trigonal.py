"""Check conic-bundle adjunction, direction-root bounds and the ruled image."""
profiles = [(g, m, a) for g in range(2, 4) for m in range(2, 6) for a in range(5)
            if m+a == 2*g-3]
assert profiles == [(3, 2, 1), (3, 3, 0)]
for deg, min_horizontal, expected in [(2, 0, [(-2, 0, 0)]), (1, 1, [(-3, 1, 0)])]:
    pairs = [(square, horizontal, 4+square-deg)
             for square in range(-4, 0) for horizontal in range(min_horizontal, 4)
             if square+horizontal <= -2 and 4+square >= deg]
    assert pairs == expected
def pair(a, b, c, d):
    return a*c+a*d+b*c
assert pair(2, 3, 2, 3) == 16
assert pair(2, 3, -2, -1) == -12
assert 1+(16-12)//2 == 3
assert pair(2, 3, 1, -1) == 3
print("PASS: remaining sectional profiles, negative-root budgets, and the smooth ruled genus-three image")
