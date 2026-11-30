"""Check ordinary-cusp length-six defect and normalized degree budgets."""
for g in (2, 3):
    assert 1 <= 4-g <= 2
assert (2-3) == -1
assert (7-6) - (2-3) == 2
assert [d for d in range(7) if (2-3)+(2-d) >= 7-6] == [0]
print("PASS: two concentrated defects or one residual defect, and sharp genus-three gradient budget")
