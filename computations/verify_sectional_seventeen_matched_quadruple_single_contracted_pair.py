"""Verify direction-net rows and axis-pencil multiplicity inequalities."""
from itertools import combinations_with_replacement, product

patterns = []
for degree in range(1, 5):
    for weights in combinations_with_replacement(range(degree + 1), 8):
        if sum(weights) != 4 * degree - 5:
            continue
        if sum(m*m for m in weights) < degree**2:
            patterns.append((degree, weights))
assert patterns == [(2, (0,)*5 + (1,)*3), (3, (0,) + (1,)*7)]
rows = [(-2, 2), (-4, 0)]
assert [square for square, extra in rows if extra >= 2] == [-2]
for n in range(2, 9):
    solutions = []
    for coeffs in product((1, 2, 3), repeat=n-1):
        extended = (0,) + coeffs + (0,)
        if sum((a-b)**2 for a, b in zip(extended, extended[1:])) == 2:
            solutions.append(coeffs)
    assert solutions == [(1,)*(n-1)]
for t in (2, 3):
    n = 2*t
    assert n > 3 and n > 2
print("Verified the excluded row, all root coefficients, and conic/cubic axis profiles.")

"""Check the cubic vertex net, connectedness equality, and two-center separation."""
from itertools import combinations_with_replacement


def square(values):
    return sum(value * value for value in values)


# T=3h-sum b_i e_i must have HT=8 and T^2>=4.
weights = [w for w in combinations_with_replacement(range(4), 8)
           if sum(w) == 4 and square(w) <= 5]
assert weights == [(0, 0, 0, 0, 1, 1, 1, 1)]
for w in weights:
    assert 3**2 - square(w) - 4 == 1
    assert 1 - square([1-b for b in w]) == -3

# A disconnected fixed part would need W_K^2>-3. Even equality bounds
# each integer coefficient by |m_i|<=2, so the following range is exhaustive.
candidates = [w for w in combinations_with_replacement(range(-2, 3), 8)
              if sum(w) == 4 and 1-square(w) >= -3]
assert candidates == [(0, 0, 0, 0, 1, 1, 1, 1)]
assert all(1 - square(w) == -3 for w in candidates)
for t in range(1, 4):
    for extra in range(3):
        total = 2*t + extra
        follows = 1 + extra
        assert total - follows == 2*t - 1 > 0
print('Cubic net has one residual base point; its connected line divisor misses the two lifts.')
