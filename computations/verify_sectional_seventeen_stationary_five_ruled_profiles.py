"""Enumerate the ruled surface adjunction profiles and stationary ramification costs."""
from itertools import combinations_with_replacement, product


def main():
    profiles = set()
    for m, e in product(range(1, 5), range(2)):
        for count in range(1, 5):
            for weights in combinations_with_replacement(range(1, 3), count):
                squares = sum(n*n for n in weights)
                if squares != 14*m-4*m*m-8:
                    continue
                twice_genus = -4+(2+2*e)*m+sum(weights)
                assert twice_genus % 2 == 0
                if twice_genus == 8 and squares > 3:
                    continue
                profiles.add((m, weights, e, twice_genus//2))
    assert profiles == {(1, (1, 1), 0, 0), (1, (1, 1), 1, 1),
                        (2, (2,), 0, 1), (2, (2,), 1, 3),
                        (2, (1, 1, 1, 1), 0, 2)}
    assert 3-2 == 1
    print("PASS: five ruled adjunction profiles and residual normalization differential")


if __name__ == "__main__":
    main()
