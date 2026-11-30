"""Enumerate base clusters and verify the genus-three plane model intersections."""
from itertools import combinations_with_replacement


def main():
    profiles = [(m, (3+sum(m))//2) for count in range(5)
                for m in combinations_with_replacement((1, 2), count)
                if 4*(8+sum(i*i for i in m)) <= 49 and sum(m) % 2 == 1]
    assert profiles == [((1,), 2), ((1, 1, 1), 3)]
    assert 3**2-5 == 4 and 4**2-5 == 11 and 3*4-5 == 7
    assert 5*11 > 7**2
    assert 4**2-8 == 8 and (4-1)*(4-2)//2 == 3
    print("PASS: odd base-cluster sums, Hodge exclusion and five-plus-three centers")


if __name__ == "__main__":
    main()
