"""Check the length-independent Riemann--Roch obstruction for the conic bundle."""
profiles = [(g, m, a) for g in range(4) for m in range(2, 9) for a in range(9)
            if 2*g-2 == 8+m-7+a]
assert profiles == [(3, 2, 1), (3, 3, 0)]
for g, m, a in profiles:
    lower = 2+g-1-m-a
    assert lower == 1 and 8-7 == 1
    assert (2*g-2+1)+1-g == g
    assert 7-2 == 2*g-2+1
print("PASS: adjunction profiles, residual section bound, and the fixed point of the degree-five system")
