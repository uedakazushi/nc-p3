"""Check three-point interpolation on the root line and the cusp quotient."""
from itertools import combinations


def main():
    prime = 11
    line = [(1, t) for t in range(prime)] + [(0, 1)]
    for triple in combinations(line, 3):
        vandermonde = 1
        for (s, t), (u, v) in combinations(triple, 2):
            vandermonde *= s*v - t*u
        assert vandermonde % prime
        for fixed in line:
            assert sum(z != fixed for z in triple) >= 2
    positive_orders = set(range(2, 14))
    assert positive_orders - {a+b for a in positive_orders for b in positive_orders} == {2, 3}
    print("Verified the three-root obstruction, two separate directions, and cusp residue generators.")


if __name__ == "__main__":
    main()
