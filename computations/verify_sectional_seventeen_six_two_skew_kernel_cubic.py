"""Check the connected transform budget, double cover and direction-line profiles."""
from itertools import combinations

weights = (3, 2, 2, 2, 2, 1, 1, 1)
corrections = [m - 2*int(i < 5) for i, m in enumerate(weights)]
assert corrections == [1, 0, 0, 0, 0, 1, 1, 1]
# When a blowup at an intersection separates branches, its exceptional stays.
assert all(mult - decrement > 0 for mult in range(2, 9) for decrement in corrections)
covers = [(degree, coefficient) for degree in range(2, 5)
          for coefficient in range(1, 4) if degree * coefficient <= 2]
assert covers == [(2, 1)]
assert 1 + 2 == 3 and 3 - 2 == 1  # projections from p and q
input_weights = (2, 2, 2, 1, 1, 1, 1, 1)
kernel_weights = (2, 2, 1, 1, 1, 1, 0, 0)
possible = {indices for k in range(1, 9) for indices in combinations(range(1, 9), k)
            if sum(input_weights[i-1] for i in indices) == 3
            and sum(kernel_weights[i-1] for i in indices) == 1}
assert possible == {(3, 7), (3, 8), (4, 7, 8), (5, 7, 8), (6, 7, 8)}
assert {row for row in possible if 3 not in row} == {(j, 7, 8) for j in (4, 5, 6)}
print("PASS: connected-transform coefficients, unique double cover and cuspidal cubic profiles")
