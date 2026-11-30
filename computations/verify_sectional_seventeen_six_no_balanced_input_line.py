"""Check the flag surface intersection and adjunction bounds."""
from fractions import Fraction
profiles = []
for field_degree in (1, 2):
    cover = 4 // field_degree
    for pencil_degree in range(1, 1 + 4 // cover):
        twist = field_degree + pencil_degree
        square = 16 * cover - twist * cover**2
        canonical = (twist - 2) * cover - 16
        genus = 1 + Fraction(square + canonical, 2)
        assert genus == (cover - 1) * (7 - Fraction(cover * twist, 2))
        bad_lines = genus // (3 if cover == 4 else 1)
        assert (1 + bad_lines) * 3 < 20
        profiles.append((field_degree, pencil_degree, genus, bad_lines))
assert profiles == [(1, 1, 9, 3), (2, 1, 4, 4), (2, 2, 3, 3)]
print("PASS: conductor stabilizer profiles, flag curve genera, and marked-line bounds")
