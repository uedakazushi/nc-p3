"""Check centre multiplicities for the candidate axis divisors of input degree three."""
from itertools import product

solutions = []
for a, near, s, t in product(range(4), repeat=4):
    n = a + near + 2*(s+t)
    if a >= near and 2*n - (a+near+s+t) == 3:
        solutions.append((a, near, s, t, n))
root = [v for v in solutions if v[0] == v[1]]
assert set(root) == {(0, 0, 1, 0, 2), (0, 0, 0, 1, 2)}
prior = [v for v in solutions if v[1] == 0 and v[0] > 0]
assert prior == [(3, 0, 0, 0, 3)]
two_pairs = [v for v in solutions if v[1] == 0 and v[2] == v[3]]
assert two_pairs == prior
assert all(a-near > 2 for a, near, _, _, _ in prior)
assert not any(2*d + 1 + r == 2 for d in range(1, 3) for r in range(3))
print("Both exceptional multiplicity contradictions and the unique conic degree verified.")
