"""Check the exceptional lines and adjoint classes in the two genus-three rows."""
from itertools import combinations


def product(left, right):
    return left[0]*right[0]-sum(x*y for x, y in zip(left[1:], right[1:]))


def divisor(degree, positions, multiplicity=1):
    return (degree, *(multiplicity if i in positions else 0 for i in range(6)))


def difference(left, right):
    return tuple(x-y for x,y in zip(left, right))


P = divisor(3, range(6))
lines = [divisor(0, (i,), -1) for i in range(6)]
lines += [divisor(1, pair) for pair in combinations(range(6), 2)]
lines += [divisor(2, five) for five in combinations(range(6), 5)]
assert len(set(lines)) == 27
assert all(product(P, line) == 1 and product(line, line) == -1 for line in lines)
plane_row = (4,1,1,1,1,1,0)
pencil_row = (5,3,1,1,1,1,1)
for J in (plane_row, pencil_row):
    assert (product(P,J), product(J,J)) == (7,11)
E = divisor(0, (5,), -1)
assert [line for line in lines if product(plane_row,line)==0] == [E]
assert min(product(pencil_row,line) for line in lines) == 1
h = divisor(1, ())
F = divisor(1, (0,))
assert difference(difference(plane_row,P),E) == h
assert difference(pencil_row,P) == tuple(2*n for n in F)
assert (product(P,F),product(pencil_row,F),product(F,F),product(h,plane_row)) == (2,2,0,4)
print("Verified both genus-three rows, their null exceptional classes, and the adjoint pencil degrees.")
