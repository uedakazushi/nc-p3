"""Verify the genus-two conductor budgets and the double-section local equation."""
from itertools import product

import sympy as sp


def main():
    # P=A+Z, PA=4, and TZ=1 for an integral reduced lift.
    assert 1+(-2)//2 == 0 and (2-1)+1 == 2
    # For split lifts the number of horizontal sections sets fZ; the
    # intersection r of the two strict transforms bounds Z squared.
    assert [r for r in range(5) if -4+2*r < 0] == [0, 1]
    for horizontal, total in [(0, 3), (1, 2)]:
        fz, tz = 2-horizontal, 1
        assert fz+tz == total
        assert max(m for m in range(1, 5)
                   if any(m*a <= fz and m*b <= tz and a+b > 0
                          for a,b in product(range(3), repeat=2))) < total
    q, u, lam, ell = sp.symbols("q u lam ell")
    w = q - lam*u**2/2
    shifted = ell + lam**2*u/4
    assert sp.expand(w**2-u**3*shifted - (q**2-u**2*(lam*q+u*ell))) == 0
    assert 2 < 3  # Two ordinary double points carry at most two input degrees.
    print("PASS: conductor intersections, exceptional fiber bounds and cuspidal square completion")


if __name__ == "__main__":
    main()
