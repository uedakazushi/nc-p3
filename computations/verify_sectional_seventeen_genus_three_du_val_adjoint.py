"""Check the Hodge and integral numerical alternatives in the genus-three adjoint."""
from fractions import Fraction
from itertools import combinations_with_replacement

profiles = []
for count in range(1, 4):
    for mult in combinations_with_replacement(range(1, 4), count):
        if sum(mult) == 3 and 3*(8 + sum(m*m for m in mult)) <= 49:
            profiles.append(mult)
assert profiles == [(1, 2), (1, 1, 1)]

# If the adjoint is composed with a pencil, its fixed part B is orthogonal
# to H, and (F-H/4)^2 = -1/2. The right-hand bound is nonnegative
# only for B.F=0 or 2, since B.F=2*p_a(F).
assert Fraction(2)**2/Fraction(8) == Fraction(1, 2)
assert [d for d in range(0, 9, 2) if -2*d*d+4*d >= 0] == [0, 2]


def nonnegative_profiles(n, degree, square, canonical_product):
    total = 3*degree + canonical_product
    square_sum = degree*degree-square
    return [m for m in combinations_with_replacement(range(int(square_sum**0.5)+1), n)
            if sum(m)==total and sum(c*c for c in m)==square_sum]


assert nonnegative_profiles(8,4,8,-4) == [(1,)*8]
assert nonnegative_profiles(9,4,8,-4) == [(0,)+(1,)*8]
assert nonnegative_profiles(8,4,3,-3) == [(0,)+(1,)*5+(2,)*2]
assert nonnegative_profiles(9,3,3,-3) == [(0,)*3+(1,)*6]
print("Verified both extra-centre types, the fixed-pencils bound and all three plane profiles.")
