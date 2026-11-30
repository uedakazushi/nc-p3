"""The unique-moving transverse exponents, length surplus and parity."""
profiles = [(j, i, 2*i+1, (j-2*i)//2)
            for j in (4, 5) for i in (1, 2) if min(i, j-2*i) == 1]
assert profiles == [(4, 1, 3, 1), (5, 1, 3, 1), (5, 2, 5, 0)]
assert 6-5 < 2
assert 7-6 == 4-3
assert all(2*d != 3 for d in range(4))
print("PASS: transverse intermediates, triple-point cost, equality of surpluses, and Veronese parity")
