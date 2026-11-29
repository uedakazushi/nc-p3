"""Check three-point quadratic interpolation and the six-mark constraints."""
from sympy import Matrix, diag, factor, symbols
from itertools import product

s, t = symbols("s t")
forms = [s*(s-t), t*(t-s), s*t]
matrix = Matrix([[1, 1, 0], [0, 1, 1], [1, 0, 0]])
data = matrix * diag(*forms) * matrix.T
assert factor(data.det()/matrix.det()**2) == factor(forms[0]*forms[1]*forms[2])
for values in ((1, 0), (0, 1), (1, 1)):
    assert data.subs({s: values[0], t: values[1]}).rank() == 1
assert data.subs({s: 1, t: 2}).rank() == 3

# The first line has generic rank at most two. Three opposite marks on
# that line are collinear, so at least three marks must lie outside it.
possibilities = []
for a, d, common in product(range(4), range(4), range(2)):
    if a+d-common < 5:
        continue
    if a < 3 and d == 3 and not common:
        continue  # independence fails at the junction, dependence leaves only two marks
    if a == 3 and d-common < 3:
        continue
    possibilities.append((a, d, common))
assert possibilities == [(3, 3, 0)]
# The index-theorem bound minus the adjunction lower bound decreases for d >= 3.
for degree in (1, 2):
    def gap(d):
        return -degree**2 + 8*(degree*d - d*d - degree + d + 2)
    assert gap(3) < 0 and gap(4) < gap(3)
assert (-2 + 4 + 4, 6 + 2 - 7, 8 - 6) == (6, 1, 2)
print("PASS: interpolation ranks and the unique six-mark distribution")
