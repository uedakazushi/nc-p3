"""Check root coefficients in the disjoint-support plane-quartic argument."""
from itertools import product


def partitions(total, cap=None):
    if total == 0:
        yield ()
        return
    for part in range(min(total, cap or total), 0, -1):
        for rest in partitions(total - part, part):
            yield (part,) + rest


def check_reduced(lengths, marked):
    """Two distinct lines through marked may have only their first step in common."""
    ranges = [range(length + 1) for length in lengths]
    count = 0
    for left in product(*ranges):
        right = tuple(a + (i == marked) - p for i, (a, p) in enumerate(zip(lengths, left)))
        if any(not 0 <= q <= a for a, q in zip(lengths, right)):
            continue
        if sum(left) != 3 or sum(right) != 3:
            continue
        if any(min(p, q) != (i == marked) for i, (p, q) in enumerate(zip(left, right))):
            continue
        for i, a in enumerate(lengths):
            differences = [int(k <= left[i]) + int(k <= right[i]) - 1 for k in range(1, a + 1)]
            assert differences == [int(i == marked and k == 1) for k in range(1, a + 1)]
        assert sorted((left[marked], right[marked])) == [1, lengths[marked]]
        count += 1
    return count


def check_double(lengths, marked):
    """Expand the old effective root minus twice its single plane component."""
    totals = [a + (i == marked) for i, a in enumerate(lengths)]
    if any(value % 2 for value in totals):
        return None
    contacts = [value // 2 for value in totals]
    assert sum(contacts) == 3
    for i, (a, y) in enumerate(zip(lengths, contacts)):
        total_coeffs = [1 if k <= y else -1 for k in range(1, a + 1)]
        assert sum(total_coeffs) == (i == marked)
        if i == marked:
            assert 2 * y - a == 1
            total_coeffs.append(-1)  # the unused final old centre
        strict_coeffs = [sum(total_coeffs[:k]) for k in range(1, len(total_coeffs) + 1)]
        assert min(strict_coeffs) >= 0 and strict_coeffs[-1] == 0
        if i == marked:
            assert strict_coeffs[-2] == 1
    return tuple(sorted(contacts, reverse=True))


def main():
    reduced_count = 0
    double_contacts = set()
    for lengths in partitions(5):
        for marked in range(len(lengths)):
            reduced_count += check_reduced(lengths, marked)
            pattern = check_double(lengths, marked)
            if pattern:
                double_contacts.add(pattern)
    assert reduced_count > 0
    assert double_contacts == {(3,), (2, 1), (1, 1, 1)}
    print("Disjoint-support root coefficients verified for all partitions of the five common centres.")


if __name__ == "__main__":
    main()
