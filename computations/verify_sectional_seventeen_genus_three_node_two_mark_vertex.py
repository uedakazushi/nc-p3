"""Exhaust the root-chain pencil profiles in the two-mark old-terminal case."""
from itertools import combinations


def profiles(degree):
    if degree == 2:
        for ones in combinations(range(8), 3):
            yield tuple(int(i in ones) for i in range(8))
    else:
        for zero in range(8):
            yield tuple(int(i != zero) for i in range(8))
        for double in range(8):
            for zeros in combinations(set(range(8)) - {double}, 2):
                yield tuple(2 if i == double else int(i not in zeros) for i in range(8))


def verify():
    for ends in [(3,), (1, 3), (2, 3), (1, 2, 3)]:
        chains = list(zip((0,) + ends, ends)) + [(3, 5), (5, 7), (7, 8)]
        for first, end in chains[:-3]:
            for d in (2, 3):
                lines = [()] if d == 3 else [(a, b, b+1, 7)
                                              for a, _ in chains[:-3] for b in (3, 5)]
                found = 0
                for line in lines:
                    for m in profiles(d):
                        if any(m[k] < m[k+1] for i, j in chains for k in range(i, j-1)):
                            continue
                        coeff = [v - 1 + int(i < 3) + int(i in line) for i, v in enumerate(m)]
                        if any(sum(coeff[i:j]) != int(j in (end, 8)) for i, j in chains):
                            continue
                        found += 1
                        if d == 3:
                            assert 9 - sum(v*v for v in m) == 0
                            assert (3 - sum(m[:3]), m[7]) == (2, 2)
                            continue
                        assert first in line
                        vertical = {i for start, stop in chains for i in range(start, stop)
                                    if sum(coeff[start:i+1])}
                        assert vertical == set(range(first, end)) | {7}
                        omitted = (set(line) - {first}) | {end-1}
                        remaining = set(range(8)) - omitted
                        assert len(remaining) == 4 and len(remaining & {0, 1, 2}) == 2
                        assert 9 - len(remaining) - 3 == 2
                assert found == (2 if d == 2 else 1)


if __name__ == "__main__":
    verify()
    print("Two-mark terminal profiles, fixed chains and vertex-net squares verified")
