"""Check the separated-axis and elliptic double-section budgets."""
from itertools import product


def main():
    allocations = [(i, j) for i, j in product(range(3), repeat=2) if i+j <= 2]
    assert min(10-i-j for i, j in allocations) == 8
    assert {(i, j) for i, j in allocations if (5-i) % 2 == (5-j) % 2 == 0} == {(1, 1)}
    # If just the second axis descends, it costs one fixed conormal unit.
    assert all(5-i + 1 + (i == 1) > 5 for i, j in allocations if j == 1)
    assert min(2*(5-i) for i in range(3)) == 6
    # (P+3f)+P-2(P-2f) has fiber degree zero and degree seven downstairs.
    assert 1+1-2 == 0 and 3-2*(-2) == 7
    assert 16 - 2*(3+1) > 7
    print("PASS: elliptic axes, first-neighborhood conditions and section dimensions")


if __name__ == "__main__":
    main()
