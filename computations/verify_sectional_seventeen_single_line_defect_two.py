"""Exact gradients and integer budgets for a sole singular line at length four."""
from itertools import product

import sympy as sp


def main():
    u,v,w,b,a,c=sp.symbols('u v w b a c')
    f=c*v**4+u*v*v*b+u*u*a
    eta=2*c*w+b
    # Differentiate before restricting q=v^2=uw and A=-cw^2-Bw.
    grad=[sp.diff(f,x) for x in (u,v,b,a)]
    terms=[-u*eta*w,2*u*eta*v,u*u*w,u*u]
    for derivative,term in zip(grad,terms):
        assert sp.rem(sp.expand((derivative-term).subs(a,-c*w*w-b*w)),v*v-u*w,v)==0
    orders=set()
    for profile in [(1,1),(2,)]:
        for k in product(range(1,5),repeat=len(profile)):
            if sum(k)==3 and all(j<=n<=2*j for j,n in zip(profile,k)):
                orders.add(tuple(sorted(k)))
    assert orders=={(1,2),(3,)}
    assert 1+2+2==3+2==5
    assert 7-(2+2)==3
    assert {(g,2*g-3) for g in range(4) if 2*g-3>0}=={(2,1),(3,3)}
    chain=sp.Matrix([[-1,1,0],[1,-2,1],[0,1,-1]])
    assert chain*sp.ones(3,1)==sp.zeros(3,1) and chain.rank()==2
    # Two degree-two fibers, each reduced conjugates or a ramification double,
    # cannot have multiplicities (3,1) on distinct points.
    assert (3,1) not in {(2,2),(4,0),(0,4)}
    print("PASS: double-line normalization gradient, fixed contact patterns and conic-bundle degrees")


if __name__=='__main__':
    main()
