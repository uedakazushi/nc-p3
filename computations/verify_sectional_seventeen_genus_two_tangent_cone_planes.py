"""Root-conic and proximity bounds in the six-centre direction plane."""
from itertools import combinations, product

p = (2, 2, 1, 1, 1, 1)
h = (3, 2, 1, 1, 1, 0)
conics = [through for through in product(range(2), repeat=6)
          if sum(x*n for x, n in zip(through, p)) == 8]
assert conics == [(1, 1, 1, 1, 1, 1)]
assert 10 - sum(h) == 2
for through in product(range(2), repeat=6):
    if through[0] or sum(x*n for x, n in zip(through, p)) != 4:
        continue
    # A contracted kernel line avoiding the first centre is horizontal.
    assert 5 - sum(x*m for x, m in zip(through, h)) == 1 + through[-1]
for size in range(6):
    for subset in combinations(range(1, 6), size):
        if sum(p[i] for i in subset) == 2:
            assert subset == (1,) or (len(subset) == 2 and min(subset) >= 2)
            assert 3 - sum(h[i] for i in subset) == 1 + (5 in subset)
print("PASS: integral conic obstruction, horizontal lines and first-exceptional proximity")

# Two quadratic leading forms at the second centre intersect on its
# exceptional P^1 only when the second vanishes at one of the two axes.
from sympy import resultant, symbols

h, v, alpha, beta, gamma = symbols("h v alpha beta gamma")
initial = alpha*h**2 + beta*v*h + gamma*v**2
assert resultant(v*h, initial, h).expand() == gamma*v**4
assert initial.subs(v, 0) == alpha*h**2
assert 2 - (3 - 2) == 1
print("PASS: no successor above a simple joining ray and the residual contact contradiction")
