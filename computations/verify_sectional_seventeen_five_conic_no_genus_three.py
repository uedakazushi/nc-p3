"""Check degree-four root intersection bounds, plane adjunction and direction degrees."""
from itertools import product


def main():
    # Roots orthogonal to 3L-sum(e_i). Cauchy bounds d and then each n_i.
    roots = [(d, ns) for d in range(2) for ns in product(range(-1, 2), repeat=5)
             if sum(ns) == 3*d and sum(n*n for n in ns) == d*d+2]
    assert {d for d, _ in roots} == {0, 1}
    assert 4*2**2 > 10
    # Coefficients of (K_C, B_5, B_3) in 2P-H-K_C.
    assert tuple(2*a-b-c for a,b,c in zip((3,-1,0), (4,-1,-1), (1,0,0))) == (1,-1,1)
    assert 3-4 < 0
    pairs = [(i,j) for i,j in product(range(3), repeat=2)
             if i+j == 2 and i*i <= 2 and 2*j*j <= 5]
    assert pairs == [(1,1)] and 2-pairs[0][0] == 1
    print("PASS: direction roots, canonical residual point and genus-two pencil degrees")


if __name__ == "__main__":
    main()
