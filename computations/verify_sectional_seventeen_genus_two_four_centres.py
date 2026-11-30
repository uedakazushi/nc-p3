"""Check elementary-transform intersections, free chains and mark budgets."""

from itertools import product

from verify_cofactor_nineteen_clusters import blow_up_corners, fixed_points, intersection


def intersect(left, right):
    return left[0]*right[0] - sum(a*b for a, b in zip(left[1:], right[1:]))


fibre = (1, 1, 0)
contracted = (1, 1, 1)
anticanonical = (4, 2, 2)
input_class = tuple(a+b for a, b in zip(anticanonical, fibre))
assert input_class == (5, 3, 2)
assert intersect(input_class, contracted) == intersect(anticanonical, contracted) == 0
assert intersect(input_class, input_class) - 4 == 8
assert intersect(input_class, fibre) == 2

for labels, expected in [(2, {((1, 1), (1, 1)), ((2, 2),)}),
                         (4, {((2, 1), (2, 1)), ((4, 2),)})]:
    chains = set()
    for count in range(1, labels+1):
        for lengths in product(range(1, labels+1), repeat=count):
            if sum(lengths) != labels:
                continue
            for contacts in product(range(1, 3), repeat=count):
                if sum(contacts) == 2 and all(2*r == labels*j for r, j in zip(lengths, contacts)):
                    chains.add(tuple(sorted(zip(lengths, contacts))))
    assert chains == expected

assert intersection(blow_up_corners(fixed_points(2, 3, 19, 113))) == 16
profiles = [(has_line, marks, exceptions)
            for has_line, marks, exceptions in product(range(2), range(4), range(3))
            if (has_line or marks <= 1) and 20-marks-exceptions <= 16-has_line]
assert profiles == [(1, 3, 2)]
print("Ruled classes, all four chain partitions, length sixteen and residual isotropic counts verified")
