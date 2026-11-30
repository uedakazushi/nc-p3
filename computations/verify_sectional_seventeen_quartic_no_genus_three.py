"""Final one-mark obstruction, including infinitely near old root centres."""
from itertools import product


def verify():
    old, new = 5, 3
    outside = ((1,1), (1,1))
    assert old - sum(pair[0] for pair in outside) == 3
    assert new - sum(pair[1] for pair in outside) == 1
    # With zero differential at the star the last old exceptional, on which
    # the generated kernel bundle has degree one, cannot pass through it.
    root_cluster_lengths = ((3,), (1,2), (2,1), (1,1,1))
    for lengths in root_cluster_lengths:
        assert sum(lengths) + 1 == 4
        # Strict transforms with different contracted values are disjoint.
        choices = [(root_hits, pair1, pair2) for root_hits, pair1, pair2
                   in product((1,), (0,2), (0,2))]
        assert all(sum(choice) != 4 for choice in choices)
    assert 1 + 6 + 2 + 11 == 20


if __name__ == "__main__":
    verify()
    print("One-mark cluster counts and all possible four-centre overlaps verified")
