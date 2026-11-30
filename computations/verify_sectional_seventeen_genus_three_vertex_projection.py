"""Check transverse jet interpolation, sectional genus and eight-centre profiles."""

from itertools import combinations_with_replacement
from math import comb


def generic_multiplicity(degree, marks):
    # A coefficient of transverse order j must vanish 3-j times at each mark.
    return next(j for j in range(4) if marks * (3 - j) <= degree)


def centre_profiles(degree):
    result = set()
    for profile in combinations_with_replacement(range(degree + 1), 8):
        if sum(profile) != 4 * degree - 8 or profile == (1,) * 8:
            continue
        if sum(comb(b, 2) for b in profile) > comb(degree - 1, 2):
            continue
        square = degree**2 - sum(b**2 for b in profile)
        if square > 2:
            result.add(tuple(b for b in profile if b))
    return result


if __name__ == '__main__':
    assert [generic_multiplicity(1, s) for s in (1, 2)] == [2, 3]
    assert [generic_multiplicity(2, s) for s in (1, 2, 3)] == [1, 2, 3]
    for marks_on_conductor in range(4):
        other = 14 - marks_on_conductor
        delta = 6 + other + (3 if marks_on_conductor >= 2 else 0)
        assert delta > 18
        assert 3 + (other + 1) // 2 > 8
    assert centre_profiles(3) == {(1, 1, 1, 1), (1, 1, 2)}
    assert centre_profiles(4) == {(1,) * 6 + (2,), (1,) * 4 + (2, 2)}
    print("PASS: vertex jets, genus defect, contracted directions, four centre profiles")
