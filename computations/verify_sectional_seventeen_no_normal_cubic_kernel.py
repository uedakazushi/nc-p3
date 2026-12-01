"""Enumerate rational ruled cubic inverse-system rows before further exclusions."""
from collections import Counter

expected = {
    1: {(0, (1,)*3)},
    2: {(1, (2,2)), (2, (2,)+(1,)*4), (3, (1,)*8)},
    3: {(2, (2,)+(1,)*3), (3, (1,)*7)},
}
rows = []
for j in (1,3):
    for ruling in range(1,4):
        if j == 3 and 7-3*ruling < 0:
            continue
        square_sum = 14*ruling-3*ruling*ruling-8
        cases = set()
        assert 0 <= square_sum < 9
        for doubles in range(square_sum//4+1):
            ones = square_sum-4*doubles
            twice_genus = ruling+2*doubles+ones-4
            if twice_genus % 2 == 0 and 0 <= twice_genus <= 8:
                case = (twice_genus//2,(2,)*doubles+(1,)*ones)
                cases.add(case)
                rows.append((j,ruling,case))
        assert cases == expected[ruling]
assert Counter(row[0] for row in rows) == {1:6,3:4}
print("birational nonnormal cubic numerical upper bounds: F1 six and F3 four")
