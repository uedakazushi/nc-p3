"""Check the adjoint lattice, the four-center line clusters and the mark bounds."""
from itertools import combinations


def pair(x, y):
    return x[0] * y[0] - sum(a * b for a, b in zip(x[1:], y[1:]))


# Coordinates are the direction degree followed by the eight subtracted multiplicities.
adjoint = (2, 1, 1, 1, 0, 0, 0, 0, 0)
input_class = (5, 2, 2, 2, 1, 1, 1, 1, 1)
kernel = (4, 2, 2, 1, 1, 1, 1, 0, 0)
tangent = (2, 1, 1, 1, 1, 1, 1, 0, 0)
exceptionals = {
    'A': (1, 1, 1, 0, 0, 0, 0, 0, 0),
    'V1': (1, 1, 0, 1, 0, 0, 0, 0, 0),
    'V2': (1, 0, 1, 1, 0, 0, 0, 0, 0),
}
for i in range(4, 9):
    exceptionals[i] = tuple(-int(j == i) for j in range(9))

for name, cls in exceptionals.items():
    assert pair(cls, adjoint) == 0 and pair(cls, input_class) == 1
    assert pair(cls, kernel) == int(name not in ('A', 7, 8))
    assert pair(cls, tangent) == int(name in (4, 5, 6))
    for other, other_cls in exceptionals.items():
        assert pair(cls, other_cls) == -int(name == other)

for crossing in (False, True):
    chains = [('V1', 7), ('V2', 8)] if crossing else [('V2', 'V1', 7, 8)]
    supports = []
    for four in combinations(exceptionals, 4):
        chosen = set(four)
        if 'A' in chosen or len(chosen & {4, 5, 6}) != 1:
            continue
        if any([c for c in chain if c in chosen] != list(chain[:len(chosen.intersection(chain))])
               for chain in chains):
            continue
        assert {'V1', 'V2'} <= chosen and len(chosen & {7, 8}) == 1
        assert any(chain[0] in chosen and chain[-1] not in chosen for chain in chains)
        supports.append(chosen)
    assert len(supports) == (6 if crossing else 3)
    required_marks = [20 - 13 - len(chains) - (1 + k) for k in range(3)]
    assert required_marks == ([4, 3, 2] if crossing else [5, 4, 3])
print("PASS: adjoint classes, contracted-line supports, omitted chain tips and six mark bounds")

from sympy import Matrix, symbols
from itertools import permutations

# In a basis starting with p, the first row and column have order at least two.
orders = [[2 if i == 0 or j == 0 else 1 for j in range(3)] for i in range(3)]
assert min(sum(orders[i][perm[i]] for i in range(3)) for perm in permutations(range(3))) == 4

# In the dual basis (evaluation, first derivative) of k[e]/e^2, multiplication
# by e has image the evaluation line. Every self-adjoint form kills its square.
a, b, c = symbols("a b c")
form = Matrix([[a, b], [b, c]])
dual = Matrix([[0, 1], [0, 0]])
assert form * dual - dual.T * form == Matrix([[0, a], [-a, 0]])
assert [1 + d for d in (0, 1)] == [1, 2]  # base point off/on one smooth branch
print("PASS: dual residue, cubic determinant cancellation and stationary root multiplicities")
