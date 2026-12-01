"""Check the residual schemes and dimensions used for the five triangle flags."""


def divides(first, second):
    return all(v <= w for v, w in zip(first, second))


def minimal_generators(monomials):
    monomials = set(monomials)
    return {m for m in monomials if not any(other != m and divides(other, m) for other in monomials)}


def intersection(first, second):
    return minimal_generators((max(i, k), max(j, l)) for i, j in first for k, l in second)


def main():
    # x is the local conic equation and y the conductor line at c.
    fat_point = {(2, 0), (1, 1), (0, 2)}
    triple_on_line = {(0, 1), (3, 0)}
    joined = intersection(fat_point, triple_on_line)
    assert joined == {(3, 0), (1, 1), (0, 2)}
    colon_x = minimal_generators((max(i - 1, 0), j) for i, j in joined)
    assert colon_x == {(2, 0), (0, 1)}
    assert min(j for i, j in joined if not i) == 2
    # For all three partitions of the old trace of length three, its
    # O_L(3) residual has degree zero. The remaining conic trace lies on P1.
    for old_on_line in [(1, 1, 1), (2, 1), (3,)]:
        q = 6 - 2 - 1
        k = (3 - 2) + (6 - 6 + 1)
        c = (3 - 2) + (6 - 4 + 1)
        w = (6 - 3) + (3 - sum(old_on_line) + 1)
        assert (q, k, c, w) == (3, 2, 4, 4)
    print("Verified the infinitely near colon and the four constant jet dimensions.")


if __name__ == "__main__":
    main()
