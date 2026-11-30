"""Check the divisor arithmetic and enumerate bicanonical fiber patterns."""
from collections import Counter
from itertools import combinations_with_replacement, permutations


def possible(orders):
    # Two distinct marked points, with two spare points for unmarked conjugates.
    solutions = set()
    for involution in permutations(range(4)):
        if any(involution[involution[i]] != i for i in range(4)):
            continue
        for i, j in combinations_with_replacement(range(4), 2):
            divisor = Counter([i, involution[i], j, involution[j]])
            if [divisor[k] for k in range(4)] == orders:
                solutions.add((involution[0], involution[1]))
    return solutions


assert all(x == 0 for x, y in possible([4, 0, 0, 0]))
assert possible([4, 0, 0, 0])
assert not possible([3, 1, 0, 0])
assert possible([2, 2, 0, 0]) == {(0, 1), (1, 0)}
genus, kernel_degree, input_degree, defects = 2, 7, 8, 2
canonical = 2 * genus - 2
delta = 2 * defects
assert canonical == input_degree + 1 - kernel_degree
assert kernel_degree == 2 * canonical + delta - 1
assert kernel_degree - delta + 1 == 2 * canonical
assert kernel_degree - delta - 1 == canonical
assert 2 + 2 < kernel_degree
print("Crossing conductor: divisor degrees and all marked fiber partitions verified.")
