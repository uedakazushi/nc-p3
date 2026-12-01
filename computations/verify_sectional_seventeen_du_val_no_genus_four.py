"""Check chain balance and the external-mark parity bound on ten centres."""

from itertools import combinations, product


def partitions(total, least=1):
    if total == 0:
        yield ()
    for size in range(least, total + 1):
        for tail in partitions(total - size, size):
            yield (size, *tail)


def verify_dual_divisor(lengths, old):
    """Sum the successive proper exceptionals with their forced coefficients."""
    coefficients = []
    for length, prefix in zip(lengths, old):
        signs = (1,) * prefix + (-1,) * (length - prefix)
        accumulated = 0
        for sign in signs:
            accumulated += sign
            coefficients.append(accumulated)
        if accumulated:
            return False
    return min(coefficients) >= 0


def external_bound(lengths):
    """Enumerate whole-chain hyperplanes and all signed axis parities."""
    chain_count = len(lengths)
    all_chains = (1 << chain_count) - 1
    weights = [sum(size for j, size in enumerate(lengths) if mask & (1 << j))
               for mask in range(all_chains + 1)]
    assert 3 not in weights
    complements = [mask for mask, w in enumerate(weights) if w == 4]
    max_marks = 0
    # Three disjoint complements would already require twelve centres.
    for count in range(3):
        for group in combinations(complements, count):
            if any(x & y for x, y in combinations(group, 2)):
                continue
            for odd_chains in range(all_chains + 1):
                if any((odd_chains & mask).bit_count() % 2 == 0 for mask in group):
                    continue
                assert odd_chains.bit_count() >= count
                marks = chain_count - odd_chains.bit_count() + count
                max_marks = max(max_marks, marks)
    return max_marks


def main():
    balanced = []
    for lengths in partitions(10):
        for old in product(*(range(size + 1) for size in lengths)):
            if sum(old) != 5:
                continue
            valid = verify_dual_divisor(lengths, old)
            assert valid == all(2 * prefix == size for size, prefix in zip(lengths, old))
            if valid:
                balanced.append(lengths)
    assert len(balanced) == 7
    assert [p for p in balanced if len(p) == 4] == [(2, 2, 2, 4)]
    cone_survivors = []
    for lengths in balanced:
        smooth_bound = external_bound(lengths)
        assert smooth_bound == len(lengths) < 6
        cone_bound = smooth_bound + 1
        print(lengths, 'external upper bounds:', smooth_bound, cone_bound)
        if cone_bound >= 6:
            cone_survivors.append(lengths)
    assert cone_survivors == [(2,) * 5]
    # In every balanced pair its prior exceptional has old degree 1 - 0.
    assert all(size // 2 == 1 for size in cone_survivors[0])


if __name__ == '__main__':
    main()
