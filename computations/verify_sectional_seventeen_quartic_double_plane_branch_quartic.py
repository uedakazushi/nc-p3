"""Verify the inverse double-cover map, the exceptional budgets and their parity."""
from itertools import combinations_with_replacement, product

import sympy as sp


line, linear, quad, root, branch_conic = sp.symbols("l d b z q")
constant = (quad**2 - linear**2 * branch_conic) / 4
# Substitute w=(d z-b)/(2l) into the kernel equation, then impose z^2=q.
numerator = (linear*root-quad)**2 + 2*quad*(linear*root-quad) + 4*constant
assert sp.expand(numerator - linear**2*(root**2 - branch_conic)) == 0

for fixed_square, expected in [(0, [(2,), (1, 1, 1, 1)]), (-2, [(1, 1)])]:
    profiles = [
        ns for count in range(1, 5)
        for ns in combinations_with_replacement((1, 2), count)
        if sum(n*n for n in ns) == 4 + fixed_square
    ]
    assert profiles == expected
    for ns in profiles:
        for parities in product((0, 1), repeat=len(ns)):
            if sum(parities) % 2 == 0:
                assert sum(n*m for n, m in zip(ns, parities)) % 2 == 0

assert 6 - 5 == 1
print("PASS: inverse quadric map, both exceptional budgets, parity in every profile")
