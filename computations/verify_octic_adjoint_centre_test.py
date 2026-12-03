"""Exact rank obstruction for a plane quartet and a projected conic system over Q.

Compute minors modulo a good prime. The rational forms used in the test have
denominators prime to it. Independent vanishing conditions at the centres give
the complementary upper bounds over Q.
"""

from itertools import combinations_with_replacement
from math import comb
from random import Random

import sympy as sp
from sympy.polys.matrices import DomainMatrix


PRIME = 1009
POINTS = [(0,0),(2,1),(1,5),(5,4),(3,8),(8,2),(6,7),(9,6)]


def monomials(degree):
    return [(a,n-a) for n in range(degree+1) for a in range(n+1)]


def residue(value):
    p,q = sp.fraction(value)
    return int(p)*pow(int(q),-1,PRIME) % PRIME


def rank(rows):
    return DomainMatrix.from_Matrix(sp.Matrix(rows)).convert_to(sp.GF(PRIME)).rank()


def product(f, g):
    result = {}
    for (a,b), u in f.items():
        for (c,d), v in g.items():
            index = (a+c,b+d)
            result[index] = (result.get(index,0)+u*v) % PRIME
    return result


def linear_combination(coeffs, forms):
    return {m:sum(a*f.get(m,0) for a,f in zip(coeffs,forms)) % PRIME
            for m in set().union(*forms)}


def product_map(source, old, j):
    result = []
    terms = monomials(4*j+2)
    for factors in combinations_with_replacement(source,j):
        expanded = {(0,0):1}
        for f in factors:
            expanded = product(expanded,f)
        for w in old:
            row = product(expanded,w)
            result.append([row.get(m,0) for m in terms])
    return rank(result)


def jet_rank(degree, j, extra_at_first=True):
    entries = []
    for i,(x,y) in enumerate(POINTS):
        for r,s in monomials(j if i == 0 and extra_at_first else j-1):
            entries.append([comb(a,r)*comb(b,s)*x**(a-r)*y**(b-s) if a>=r and b>=s else 0
                            for a,b in monomials(degree)])
    return rank(entries)


def example_quartics():
    terms = monomials(4)
    evaluation = sp.Matrix([[x**a*y**b for a,b in terms] for x,y in POINTS])
    basis = [{m:residue(coef) for m,coef in zip(terms,v)} for v in evaluation.nullspace()]
    assert len(basis) == 7
    rng = Random(14641)
    source = [linear_combination([rng.randrange(1,20) for _ in basis],basis) for _ in range(4)]
    return basis, source, rng


def main():
    terms = monomials(4)
    _, source, rng = example_quartics()
    old = [{m:1} for m in monomials(2) if m != (0,0)]
    projected = [linear_combination([rng.randrange(1,20) for _ in old],old) for _ in range(4)]
    assert rank([[f.get(m,0) for m in terms] for f in source]) == 4
    assert rank([[f.get(m,0) for m in monomials(2)] for f in projected]) == 4
    assert jet_rank(6,1) == 10 and jet_rank(10,2) == 27
    assert product_map(source,old,1) == 18
    assert product_map(source,old,2) == 39
    assert product_map(source,projected,1) == 16
    assert product_map(source,projected,2) == 39
    print("PASS over Q: complete relation dimensions 2,11; projected dimensions 0,1; centre rank 10 instead of 7")


if __name__ == "__main__":
    main()
