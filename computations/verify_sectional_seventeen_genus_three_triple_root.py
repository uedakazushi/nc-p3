"""Exact terminal-exceptional incidence test in the eight-centre plane model."""
from collections import Counter
from itertools import combinations, product


def chain_profiles(old, new, lower=(0, 1)):
    if not (old or new):
        yield ()
        return
    for pair in product(range(old + 1), range(new + 1)):
        if pair < lower:
            continue
        for rest in chain_profiles(old - pair[0], new - pair[1], pair):
            yield (pair,) + rest


def overlap(first, second):
    return sum(min(a, b) for a, b in zip(first, second))


def classify(profile):
    old = tuple(a for a, b in profile)
    new = tuple(b for a, b in profile)
    zero = (0,) * len(profile)
    prefixes = product(*(range(a + b + 1) for a, b in profile))
    triples, fours = [], []
    for line in prefixes:
        old_count = overlap(line, old)
        if sum(line) == 3 and old_count == 3:
            triples.append(line)
        if sum(line) == 4 and old_count <= 3:
            fours.append(line)

    patterns = Counter()
    for triple in [zero, *triples]:
        h = int(triple != zero)
        compatible = [line for line in fours if overlap(triple, line) <= 1]

        def check(lines, weights):
            if h + sum(weights) != 1 or any(w == 0 for w in weights):
                return
            ends = [b - a + t for (a, b), t in zip(profile, triple)]
            for line, weight in zip(lines, weights):
                for i, prefix in enumerate(line):
                    ends[i] += prefix * weight
            if any(d < 0 or (b == 0 and d != 0) for d, b in zip(ends, new)):
                return
            if sum(ends) + h != 2:
                return
            terms = [(3, 3, 1)] if h else []
            terms.extend((overlap(line, old), 4, weight)
                         for line, weight in zip(lines, weights))
            patterns[tuple(sorted(terms))] += 1
            assert len(terms) == 1 and terms[0] in ((3, 3, 1), (3, 4, 1))
            expected = [1] if h else [2]
            assert sorted(d for d in ends if d) == expected

        check([], [])
        for line in compatible:
            check([line], [1 - h])
        for left, right in combinations(compatible, 2):
            if overlap(left, right) > 1:
                continue
            j = next(i for i in range(len(profile)) if left[i] != right[i])
            constant = new[j] - old[j] + triple[j] + (1 - h) * right[j]
            difference = left[j] - right[j]
            for d in range(3) if new[j] else (0,):
                k, remainder = divmod(d - constant, difference)
                if remainder == 0:
                    check([left, right], [k, 1 - h - k])
    return patterns


if __name__ == "__main__":
    profiles = list(chain_profiles(5, 3))
    result = Counter()
    for profile in profiles:
        result.update(classify(profile))
    print("Chain profiles:", len(profiles), "signed supports:", dict(result))
    assert len(profiles) == 97
    assert result == {((3, 3, 1),): 59, ((3, 4, 1),): 38}
    print("PASS: unique root line and terminal conductor multiplicities")
