"""Enumerate conductor budgets and the Klein cone degree and fibre bounds."""
for a in (2, 3):
    vertical = 8 - 2*a
    feasible = [(m, s) for m in range(vertical + 1) for s in range(2, a + 1)
                if 4*s <= 2*a + m]
    assert feasible == [(vertical, 2)]
    assert all(k % a for k in range(1, a))
assert [h for h in range(1, 5) if h % 2 == 0 and 2+h <= 4] == [2]
assert 2+3-4 == 1
assert 16 + 3 < 20
print("PASS: vertical conductor exhaustion, double-axis degrees, and both smoothing bounds")
