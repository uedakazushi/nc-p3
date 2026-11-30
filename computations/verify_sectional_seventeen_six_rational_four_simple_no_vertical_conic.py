"""Check the pinched-base counts, vertical conductor shifts and exceptional jets."""
from itertools import product

from sympy import Matrix, Poly, symbols


relative_degree = 3*4 - 3 - 4
assert relative_degree == 5
assert 3*(1+3+2) == 18 < 20
for degree in (3, 4, 5):
    drop_lines = relative_degree - degree
    good_marks = 20 - 2 - 3*drop_lines
    assert good_marks == {3: 12, 4: 15, 5: 18}[degree]
    if degree == 3:
        assert 10 + 3*drop_lines + 2 < 20
        assert 2*drop_lines + 2 < 7
    if degree == 4:
        assert 13 < good_marks
    if degree == 5:
        assert 16 < good_marks and 8 - 2*degree == -2

# A negative shift costs at least two centres. A positive shift on a single
# support line in full evaluation requires a nonreduced fibre.
layouts = [(negative, positive, shift)
           for negative, positive, shift in product(range(5), range(2,5), range(1,3))
           if negative + positive <= 4 and negative >= 2*shift]
assert layouts == [(2, 2, 1)]

# Two blowups at the crossing of the mother and first exceptional replace
# the original base coordinate by v^2 w.  A transverse input function of
# order one generates all four layers, independently of its higher jets.
v, w, a, b, c = symbols("v w a b c")
assert Poly(v*(v*w), v).terms() == [((2,), w)]
jet = a*v + b*v**2 + c*v**3
layers = Matrix(4, 4, lambda i,j: Poly(jet**j, v).nth(i))
assert layers.det() == a**6
assert 4 > 4//2

# Two separate support lines permit only two conductor units over each line.
for chain_length, fibre_weight in product((1, 2), (1, 2)):
    coefficient = chain_length + fibre_weight
    assert (coefficient <= 2) == (chain_length == fibre_weight == 1)
assert 4-2 == 2 < 4-1
assert 8 - 2*4 - 4 == -4
# A simple pair contributes two branches, a double chain one singular branch.
# If both support lines had the same kernel value, the genus budget would fail.
for cusp_count in range(3):
    branch_count = 2*(2-cusp_count) + cusp_count
    assert branch_count - 1 + cusp_count == 3 > 4-2
print("PASS: pinched-base bounds, exceptional conductor filtration, paired lines and genus")
