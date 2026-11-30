"""Enumerate cubic inverse-system base profiles and verify ruling restrictions."""

from itertools import combinations_with_replacement

clusters = [c for n in range(9) for c in combinations_with_replacement((1, 2), n)]
def square(c):
    return sum(m*m for m in c)

normal = {c for c in clusters if square(c) <= 8 and sum(c) % 2 and sum(c) <= 5}
assert normal == {(1,), (1,)*3, (1, 2), (1,)*5, (1, 1, 1, 2)}
expected = {
    (0, 1): {(0, (1,)*3)},
    (0, 2): {(1, (2, 2)), (2, (1,)*4+(2,)), (3, (1,)*8)},
    (0, 3): {(2, (1, 1, 1, 2)), (3, (1,)*7)},
    (1, 1): {(1, (1,)*3)},
    (1, 2): {(4, (1,)*4+(2,))},
}
for (e, r), wanted in expected.items():
    got = set()
    for c in clusters:
        if square(c) != 14*r-3*r*r-8:
            continue
        twice_g = (1+2*e)*r+sum(c)-4
        if twice_g % 2 or not 2*e <= twice_g <= 8:
            continue
        if (e, r) == (1, 2) and 1 not in c:
            continue
        got.add((twice_g//2, c))
    assert got == wanted, (e, r, got)
assert [6-14-kp for kp in (-3, -5, -3)] == [-5, -3, -5]
assert [27-42+j for j in (13, 15)] == [-2, 0]
print("Verified inverse base profiles, excluded elliptic double centres and cubic contractions")
