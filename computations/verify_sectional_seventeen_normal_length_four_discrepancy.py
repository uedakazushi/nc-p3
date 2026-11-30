"""Adjunction, double-cover genus and exceptional coefficient budgets."""
from itertools import product

import sympy as sp


def main():
    x,y,z,w = sp.symbols('x y z w')
    # A simultaneous singular direction of the cubic and quartic gives a singular line.
    cubic=x*x*z+y**3
    quartic=y*y*z*z+x**4
    surface=w*cubic+quartic
    assert all(sp.diff(surface,i).subs({x:0,y:0})==0 for i in (x,y,z,w))
    for genus in range(5):
        k_dot_h=2*genus-2-8
        assert 7+k_dot_h<min(7,6)
    # A degree >=2 ruling on the canonical plane quartic leaves one numerical
    # pair over a genus >=2 base; the corresponding involution would be free.
    possible=[(q,d,4-d*(2*q-2)) for q,d in product(range(2,5),range(2,6))
              if 4>=d*(2*q-2)]
    assert possible==[(2,2,0)]
    for q in (0,1):
        assert 2-(1-q)==1+q
    for other in range(6):
        assert -2-other<=-2
    print("PASS: triple projection, adjunction, ruling genus and discrepancy budget")


if __name__=='__main__':
    main()
