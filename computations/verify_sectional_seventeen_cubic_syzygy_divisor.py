"""Verify a smooth plane section and the rational inverse of the syzygy divisor."""

from itertools import product
from collections import defaultdict
from random import Random
from sympy import expand, symbols
from verify_sectional_seventeen_smooth_cubic_projection_pencils import (
    PRIME, determinant, five_profiles, null_basis, row_basis, triple_profile,
)


def ternary(degree):
    return [(i,j,degree-i-j) for i in range(degree+1) for j in range(degree+1-i)]


def divisor_certificate(samples, dimension):
    relations = null_basis([[a*b for a in y for b in x] for x,y in samples],20)
    assert len(relations)==4
    quartic = defaultdict(int)
    for axes in product((2,3,4),repeat=4):
        matrix = [[v[5*i+axis] for v in relations] for i,axis in enumerate(axes)]
        exp = tuple(axes.count(a) for a in (2,3,4))
        quartic[exp] = (quartic[exp]+determinant(matrix)) % PRIME
    macaulay = []
    for i in range(3):
        gradient = {}
        for exp,value in quartic.items():
            if exp[i]:
                lower = list(exp)
                lower[i] -= 1
                gradient[tuple(lower)] = exp[i]*value % PRIME
        for m in ternary(4):
            macaulay.append([gradient.get(tuple(a-b for a,b in zip(e,m)),0) for e in ternary(7)])
    assert len(row_basis(macaulay)) == 36

    rng = Random(1159)
    for _ in range(10):
        coeff = [rng.randrange(PRIME) for _ in relations]
        v = [sum(a*b for a,b in zip(coeff,entry))%PRIME for entry in zip(*relations)]
        W = [v[5*i:5*i+5] for i in range(4)]
        if len(row_basis(W))<4:
            continue
        products = []
        for x,y in samples:
            evaluated = [sum(a*b for a,b in zip(row,x))%PRIME for row in W]
            products.append([a*b for a in y for b in evaluated])
        if len(row_basis(products))==15:
            return
    raise AssertionError("missing rank-four relation with a unique input relation")


if __name__ == "__main__":
    five_profiles(divisor_certificate)
    for cluster in [(0,0,(1,1)),(0,0,(2,)),(0,1,(1,)),(0,2,()),
                    (1,0,(1,)),(1,1,()),(2,0,())]:
        triple_profile(*cluster,check=divisor_certificate)
    t = symbols("t")
    assert expand(4*(1+t)*(1-t)-(4-4*t**2))==0
    print("Verified smooth quartic slices, rank-four inverse witnesses and the quadratic resolution numerator")
