"""Check the fixed-conductor fibre chains against the proximity recurrence."""

from itertools import product


def admissible_chain_shapes(k, marked):
    """Enumerate lengths and numbers of centres on the strict ruling in each chain."""
    total = 2 * k + marked
    if not total:
        return {((), ())}

    shapes = set()
    # Every root lies on the ruling, whose H-degree is two before the blowups.
    root_lengths = [(total,)] + [(n, total - n) for n in range(1, total)]
    for lengths in root_lengths:
        if lengths[0] < marked:
            continue
        if marked == 0 and tuple(sorted(lengths)) != lengths:
            continue
        for on_ruling in product(*(range(1, length + 1) for length in lengths)):
            strict_ruling_degree = 2 - sum(on_ruling)
            if strict_ruling_degree < 0 or k * strict_ruling_degree:
                continue
            if marked == 2 and on_ruling[0] != 1:
                continue
            valid = True
            for root, (length, hits) in enumerate(zip(lengths, on_ruling)):
                exceptional_coefficient = 0
                for position in range(length):
                    is_marked = root == 0 and position < marked
                    if position < hits:
                        exceptional_coefficient += k
                    exceptional_coefficient -= int(not is_marked)
                    if exceptional_coefficient < 0:
                        valid = False
                if exceptional_coefficient != 0:
                    valid = False
            if valid:
                shapes.add((lengths, on_ruling))
    return shapes


def predicted_shapes(k, marked):
    if not k:
        return {((marked,), (1,))} if marked else {((), ())}
    shapes = {((k + marked, k), (1, 1))}
    if marked < 2:
        shapes.add(((2 * k + marked,), (2,)))
    return shapes


def main():
    for k in range(6):
        for marked in range(3):
            actual = admissible_chain_shapes(k, marked)
            expected = predicted_shapes(k, marked)
            assert actual == expected, (k, marked, actual, expected)
    allocations = sorted(
        {tuple(sorted((i for i in (a, b, c) if i), reverse=True))
         for a in range(4) for b in range(4) for c in range(4)
         if a + b + c == 3}
    )
    assert allocations == [(1, 1, 1), (2, 1), (3,)]
    print("Fixed-conductor chain recurrence verified for k = 0,...,5 and all three marked types.")
    print("Positive fibre allocations for the six remaining centres:", allocations)


if __name__ == "__main__":
    main()
