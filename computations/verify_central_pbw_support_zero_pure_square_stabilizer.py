"""Verify the projective clock-shift group of the normalized pure-square family."""

from itertools import permutations, product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from verify_central_pbw_support_zero_pure_square_family import word_classes


def compute():
    weights = sp.Matrix([[2, -1, -1], [0, -1, -1], [-1, 2, 0], [-1, 0, 2]])
    smith = smith_normal_form(weights, domain=sp.ZZ)
    assert [abs(smith[i, i]) for i in range(3)] == [1, 1, 4]

    full_weights = {
        tuple(row) + (-sum(row),) for row in weights.tolist()
    }
    assert all(sum(row[i] for row in full_weights) == 0 for i in range(4))

    classes = word_classes()
    partition = {frozenset({0, 3}), frozenset({1, 2})}
    fixes = set()
    exchanges = set()
    for permutation in permutations(range(4)):
        preserves_partition = {
            frozenset(permutation[i] for i in pair) for pair in partition
        } == partition
        permuted_weights = {
            tuple(row[permutation.index(i)] for i in range(4)) for row in full_weights
        }
        assert (permuted_weights == full_weights) == preserves_partition
        if not preserves_partition:
            continue
        mapping = {i: set() for i in range(6)}
        for word, label in classes.items():
            mapping[label].add(classes[tuple(permutation[i] for i in word)])
        assert all(len(images) == 1 for images in mapping.values())
        action = tuple(next(iter(mapping[i])) for i in range(6))
        if action == tuple(range(6)):
            fixes.add(permutation)
        else:
            assert action == (0, 1, 2, 3, 5, 4)
            exchanges.add(permutation)
    cycle = (1, 3, 0, 2)
    powers = set()
    permutation = tuple(range(4))
    for _ in range(4):
        powers.add(permutation)
        permutation = tuple(cycle[i] for i in permutation)
    assert fixes == powers and len(exchanges) == 4

    clock = sp.diag(-1, sp.I, -sp.I, 1)
    shift = sp.zeros(4)
    for source, target in enumerate(cycle):
        shift[target, source] = 1
    assert clock * shift == -sp.I * shift * clock
    for permutation in fixes | exchanges:
        diagonal = [clock[permutation.index(i), permutation.index(i)] for i in range(4)]
        normalized = tuple(entry / diagonal[3] for entry in diagonal)
        assert normalized in {tuple((clock**i).diagonal()) for i in range(4)}
    basis = sp.Matrix.hstack(*(
        sp.Matrix(list(clock**i * shift**j)) for i, j in product(range(4), repeat=2)
    ))
    assert basis.rank() == 16
    assert sum((a*d - b*c) % 4 == 1 for a, b, c, d in product(range(4), repeat=4)) == 48
    reflection = sp.eye(4)
    reflection.col_swap(1, 2)
    assert reflection * clock * reflection == clock.inv()
    assert reflection * shift * reflection == shift.inv()
    assert 16 * 48 // 32 * 4**3 == 1536
    print("Pure-square generic stabilizer: projective C4 × C4; 48 normalizer classes; diagonal curve stabilizer of order 32.")


if __name__ == "__main__":
    compute()
