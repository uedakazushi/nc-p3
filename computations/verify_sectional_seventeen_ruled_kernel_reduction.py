"""Check all ruled adjunction profiles and the high-genus cone bound."""
for e in (0, 1):
    profiles = set()
    for m in range(1, 8):
        budget = 14*m - 4*m*m - 8
        for double in range(2):
            simple = budget - 4*double
            if simple < 0:
                continue
            g2 = -4 + (2+2*e)*m + simple + 2*double
            assert g2 % 2 == 0
            profiles.add((m, simple, double, g2//2))
    assert profiles == {(1,2,0,e), (2,4,0,2+2*e), (2,0,1,1+2*e)}
assert [(e, u, 8-u) for e in (2, 3) for u in range(4+e, 8)
        if 8-u >= 2] == [(2,6,2)]
assert 2 * 2 // 2 - 1 == 1
print("PASS: ruled adjunction profiles, cone quotient degree, and first-layer dimension")
