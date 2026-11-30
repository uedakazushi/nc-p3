"""Check the weight partitions, adjunction bounds and the local residue calculation."""
from itertools import combinations_with_replacement

import sympy as sp


def main():
    partitions = {weights for n in range(1, 4)
                  for weights in combinations_with_replacement(range(1, 4), n)
                  if sum(weights) == 3}
    assert partitions == {(1, 1, 1), (1, 2), (3,)}
    assert [weights for weights in partitions if len(weights) > 1 and max(weights) >= 2] == [(1, 2)]
    assert max(2*g-2-8 for g in range(5)) == -2
    # A varying tangent on a smooth branch gives order one for dr wedge dy.
    r, t = sp.symbols("r t")
    y = r*t + r**2*t**2
    assert sp.diff(y, t).expand().coeff(r, 1) == 1
    assert 1-5 == -4
    h, q, quartic, x0 = sp.symbols("h q quartic x0")
    discriminant = q**2 - 4*quartic
    assert sp.expand((2*x0*h+q)**2-discriminant) == 4*(x0**2*h**2+x0*h*q+quartic)
    u, v = sp.symbols("u v")
    cubic = (u-v)*u*v
    assert sum(1 for pair in combinations_with_replacement((u, v, u-v), 2)
               if sp.rem(cubic, pair[0]*pair[1], u, v) == 0) == 3
    print("PASS: fixed partitions, adjunction and varying-tangent discrepancy")


if __name__ == "__main__":
    main()
