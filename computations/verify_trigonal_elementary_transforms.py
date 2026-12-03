"""Exact Picard-lattice checks for the three marked elementary transforms."""
from fractions import Fraction


def intersection(a, b, n):
    # Basis E, f, A_1, A_2, A_3 of Bl_{z_i} F_n, with total exceptional classes.
    e, f, *exceptional = a
    ee, ff, *other = b
    return e * ff + ee * f - n * e * ee - sum(x * y for x, y in zip(exceptional, other))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def check(n, degree):
    c = (1, 0, 0, 0, 0)
    f = (0, 1, 0, 0, 0)
    a = [(0, 0, *(int(i == j) for i in range(3))) for j in range(3)]
    old = (3, degree, 0, 0, 0)
    mobile = (3, degree, -2, -2, -2)
    b = [tuple(x - y for x, y in zip(f, v)) for v in a]
    pulled = mobile
    for line in b:
        pulled = add(pulled, line)
    assert intersection(old, old, n) == 24
    assert [intersection(mobile, v, n) for v in b] == [1, 1, 1]
    assert all(intersection(x, y, n) == -int(i == j) for i, x in enumerate(b) for j, y in enumerate(b))
    assert intersection(pulled, pulled, n) == 15
    assert intersection(pulled, f, n) == 3
    assert [intersection(pulled, v, n) for v in b] == [0, 0, 0]
    if n == 2:
        assert intersection(old, c, n) == 1  # no double centre on E
        c_prime = c
        for v in b:
            c_prime = add(c_prime, v)
        assert intersection(c_prime, c_prime, n) == 1
        assert all(intersection(c_prime, v, n) == 0 for v in b)
        assert intersection(pulled, c_prime, n) == 4


for n, degree in [(0, 4), (2, 7)]:
    check(n, degree)
# D' E' >= 0 gives n <= 5/3. Require integral coefficient of f.
possible = [n for n in range(2) if Fraction(5 + 3*n, 2).denominator == 1]
assert possible == [1]
assert 1 - 3 == -2
print('F0, F2: three ruling transformations give D^2 = 15; F1 is forced. F2 directrix -> plane line.')
