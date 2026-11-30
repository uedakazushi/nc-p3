"""Bounds on conductor components in the plane model and separated contacts."""
from itertools import product

import sympy as sp


def main():
    gram=sp.diag(1,*([-1]*9))
    h=sp.Matrix([4]+[-1]*8+[0])
    p=sp.Matrix([4,-2]+[-1]*8)
    def degree(bundle,curve):
        return (bundle.T*gram*curve)[0]
    for ordinary,ninth in product(range(1,4),range(4)):
        # Intersection with H-P only depends on the multiplicities at j and 9.
        curve=sp.Matrix([3,-ordinary]+[0]*7+[-ninth])
        assert degree(h-p,curve)==ordinary+ninth>0
    for k,s in product(range(3),range(5)):
        contact=2+k-s
        if not 0<=contact<=2:
            continue
        assert s>=k and 4-s-contact==2-k
    for k in range(3):
        adjoint_z=2*6-2*5-2-k
        assert (adjoint_z>=0)==(k==0)
    from itertools import combinations_with_replacement
    possible=[m for m in combinations_with_replacement(range(7),8)
              if sum(m)==18 and sum(x*x for x in m)==42]
    assert possible==[(2,2,2,2,2,2,3,3)]
    print("PASS: strict conductor inequality and genus-four fixed/moving contact budgets")


if __name__=='__main__':
    main()
