"""Verify the hyperelliptic three-simple-centre intersection and incidence bounds."""
from fractions import Fraction

h_squared, p_squared, hp, hf, pf = 8, 3, 7, 2, 2
kf, kh = -2, -4
assert 2 * hp - kh - 2 * h_squared == 2
assert 2 * pf - kf - 2 * hf == 2
assert 1 + (h_squared - kh) // 2 - 3 == 4  # degree of the rank-three bundle
perpendicular_norm = Fraction(hf**2, h_squared)
possible_intersections = [k for k in range(4)
                          if 4 <= perpendicular_norm * (8 - 2 * k)]
assert possible_intersections == [0]
assert hp - 4 * pf == -1
for old_degree, used_centres in ((0, 2), (1, 3)):
    assert old_degree + 2 == used_centres
    non_descent = used_centres + 2 * (3 - used_centres)
    assert non_descent <= 4
    assert 3 + non_descent + 1 + 2 * 3 < 20  # degree two
    assert 8 + 3 + 3 + non_descent + 1 < 20  # degree three
assert 8 - 4 == 4
print("Conductor fibre degree 2, unique (-4) section, plane degree 4, vertex multiplicity 4.")
