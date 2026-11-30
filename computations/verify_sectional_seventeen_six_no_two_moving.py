"""Check the length-six two-moving profile and its plane budget."""
profiles = [(j, i) for j in (2, 3, 4, 5) for i in (1, 2)
            if min(i, j-2*i) == 1 and 2*i+1 == 3]
assert profiles == [(3, 1), (4, 1), (5, 1)]
assert 4-2-1 < 2
budgets = [(n, k) for n in range(4) for k in range(2, 8) if 4+2*n+k == 7]
assert budgets == [(0, 3)]
for mults in ((2,), (1, 1)):
    assert sum(2*m for m in mults) == 4
print("PASS: length-six moving profiles, residual genus and incompatible plane orders")
