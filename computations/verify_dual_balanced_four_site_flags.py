#!/usr/bin/env python3
"""Exact matrix flags, invisible rank-two factors, and visible rank descent over Q."""

from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def rank(A):
    return DomainMatrix.from_Matrix(A).rank()


def main():
    xs = sp.symbols("x1:5")
    x = sp.Matrix([xs])
    coeff = sp.Matrix([[1, 1, 1, 1], [1, 2, 3, 5], [1, 4, 9, 11], [1, 8, 27, 42]])
    m = list(x*coeff)
    gb = sp.groebner([a*b for a,b in zip(xs,m)], *xs, order="grevlex", domain=sp.QQ)
    leading = [f.LM(order=gb.order).exponents for f in gb.polys]
    bases = []
    for degree in range(6):
        words = combinations_with_replacement(range(4), degree)
        powers = [tuple(word.count(i) for i in range(4)) for word in words]
        bases.append([sp.prod(x**e for x,e in zip(xs,p)) for p in powers
                      if not any(all(a<=b for a,b in zip(rel,p)) for rel in leading)])
    assert list(map(len,bases)) == [1,4,6,4,1,0]

    @lru_cache(None)
    def multiplication(f, degree):
        coords = []
        for entry in bases[degree]:
            remainder = sp.Poly(gb.reduce(sp.expand(f*entry))[1], *xs)
            coords.append(sp.Matrix([remainder.coeff_monomial(g) for g in bases[degree+1]]))
        return sp.Matrix.hstack(*coords)

    @lru_cache(None)
    def block(D, degree):
        return sp.Matrix.vstack(*(sp.Matrix.hstack(*(multiplication(D[i,j],degree) for j in range(2)))
                                  for i in range(2)))

    D = sp.ImmutableMatrix([[xs[0],-xs[1]],[m[1],m[0]]])
    Ds = ((D,sp.ImmutableMatrix(D.adjugate())),)+tuple(
        (sp.ImmutableMatrix(sp.eye(2)*xs[j]),sp.ImmutableMatrix(sp.eye(2)*m[j])) for j in (1,2,3))
    assert sp.expand(D.det()-xs[0]*m[0]-xs[1]*m[1]) == 0
    assert rank(sp.Matrix(list(D)).jacobian(xs)) == 4
    for z,dual in Ds:
        assert (z*dual-dual*z).applyfunc(sp.expand) == sp.zeros(2)
        assert not (z*dual).applyfunc(sp.expand)[0,1]

    @lru_cache(None)
    def images(choices, degree):
        if not choices:
            return sp.zeros(2*len(bases[degree+1]),0)
        return sp.Matrix.hstack(*(block(Ds[j][v],degree) for j,v in enumerate(choices)))

    count = links = 0
    for r in range(5):
        for choices in product(range(2),repeat=r):
            count += 1
            hilbert = [2]+[2*len(bases[k])-rank(images(choices,k-1)) for k in range(1,5)]
            expected = [2*comb(4-r,k) if k <= 4-r else 0 for k in range(5)]
            assert hilbert == expected, (choices,hilbert)
            if not r:
                continue
            prev = images(choices[:-1],1)
            xblock = block(Ds[r-1][choices[-1]],1)
            flipped = choices[:-1]+(1-choices[-1],)
            predicted = images(flipped,0)
            assert rank(predicted) == 2*r
            assert rank(prev.row_join(xblock*predicted)) == rank(prev)
            assert 8-(rank(prev.row_join(xblock))-rank(prev)) == 2*r
            links += 1
    assert (count,links) == (31,30)
    print("PASS all 31 chosen flag states and all 30 block-colons, including the doubled vertex simples.")
    # Independence of all four entries prevents both a decomposable column
    # combination and any row with entries proportional to a single letter.
    assert rank(sp.Matrix(list(Ds[0][1])).jacobian(xs)) == 4
    print("PASS smooth determinant and both long rank-two factors invisible on top and bottom at every point.")

    for first,successor in (Ds[0],tuple(reversed(Ds[0]))):
        assert [rank(block(first,j)) for j in range(4)]==[2,6,6,2]
        nxt=block(successor,0)
        assert rank(nxt)==2 and block(first,1)*nxt==sp.zeros(12,2)
        assert rank(sp.Matrix(list(successor)).jacobian(xs))==4
    print("PASS the canonical integral-determinant syzygy returns after two steps with both middle ranks six.")

    # A second matrix factorization tests visible rank descent at a nonsplit
    # four-site extension of two point quotients. The nonzero extension does
    # not split by a change of lifts since x3 is outside span(x1,m1).
    p,q,u = xs[0],m[0],xs[2]
    V = sp.ImmutableMatrix([[p,u],[0,q]])
    DV = sp.ImmutableMatrix(V.adjugate())
    assert rank(sp.Matrix([p,q,u]).jacobian(xs)) == 3
    assert (V*DV-sp.eye(2)*p*q).applyfunc(sp.expand) == sp.zeros(2)
    assert (DV*V-sp.eye(2)*p*q).applyfunc(sp.expand) == sp.zeros(2)
    for M in (V,DV):
        assert [rank(block(M,j)) for j in range(4)] == [2,6,6,2]
    # Ω(C(p)) injects into the first component of Ω(coker V) as pE.
    # The corresponding quotient ranks are the components of a point module.
    for j in range(4):
        first = multiplication(p,j).col_join(sp.zeros(len(bases[j+1]),len(bases[j])))
        all_images = block(V,j)
        assert rank(all_images.row_join(first)) == rank(all_images)
        assert rank(all_images)-rank(first) == comb(3,j)
    print("PASS nonsplit triangular rank-two factorization, full linear comparison ranks and rank-one syzygy quotient.")
    # A genuinely nonlinear balanced module on the zero-determinant stratum:
    # E/(x1,x2) + E/(x1*x2). Its two linear relations are in the first row.
    uplane=sp.Matrix([[xs[0],xs[1]],[0,0]])
    quadratic=xs[0]*xs[1]
    def quadratic_rank(d):
        cols = []
        for b0 in bases[d]:
            rem=sp.Poly(gb.reduce(sp.expand(quadratic*b0))[1],*xs)
            cols.append(sp.Matrix([rem.coeff_monomial(v) for v in bases[d+2]]))
        return rank(sp.Matrix.hstack(*cols))
    assert [quadratic_rank(j) for j in range(3)] == [1,2,1]
    first_h=[1]+[len(bases[j])-rank(multiplication(xs[0],j-1).row_join(multiplication(xs[1],j-1)))
                 for j in range(1,5)]
    second_h=[1,4]+[len(bases[j])-quadratic_rank(j-2) for j in range(2,5)]
    assert [a+b for a,b in zip(first_h,second_h)] == [2,6,6,2,0]
    assert uplane.det()==0
    assert rank(block(sp.ImmutableMatrix(uplane),3))==1
    print("PASS a balanced nonlinear module with identically zero determinant and an extra quadratic relation.")


if __name__ == "__main__":
    main()
