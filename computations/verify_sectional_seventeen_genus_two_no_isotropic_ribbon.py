"""Check both elementary transformations of the non-b fibre and the final budgets."""

from itertools import product

from verify_cofactor_nineteen_clusters import intersection


def pairing(x, y):
    # Total transforms of the two rulings on F0 and the two exceptional classes.
    return x[0]*y[1] + x[1]*y[0] - x[2]*y[2] - x[3]*y[3]


f = (0, 1, 0, 0)
old_first = (0, 0, 1, 0)
new_first = (0, 1, -1, 0)
second = (0, 0, 0, 1)
H = (2, 3, -1, -1)
P = (2, 2, -1, -1)
subtract = lambda x, y: tuple(i-j for i, j in zip(x, y))
old_strict = subtract(new_first, second)
assert pairing(old_strict, old_strict) == -2
for line_bundle in [H, P]:
    assert pairing(line_bundle, new_first) == pairing(line_bundle, second) == 1
    assert pairing(line_bundle, old_strict) == 0
    for second_on_old_first in [False, True]:
        remaining = subtract(old_first, second) if second_on_old_first else old_first
        assert pairing(line_bundle, remaining) == int(not second_on_old_first)
        assert pairing(f, remaining) == 0

# F1 = plane blown up once, 2C0+4f = 4h-2e0. Blow up four simple points.
for u, v in [(17, 281), (31, 523)]:
    charts = [(u, v, 0), (-u, v-u, -4*u), (u-v, -v, -4*v)]
    for multiplicity in [2, 1, 1, 1, 1]:
        a, b, weight = charts.pop(0)
        charts.extend([(a, b-a, weight-multiplicity*a), (a-b, b, weight-multiplicity*b)])
    assert intersection(charts) == 16

for has_line, exceptions in product(range(2), range(2)):
    minimum_marks = 20 - (16-has_line) - exceptions
    assert minimum_marks > (3 if has_line else 1)
print("Both transformed fibre configurations, F1 triple length and isotropic exclusion verified")
