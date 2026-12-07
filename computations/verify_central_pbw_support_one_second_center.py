#!/usr/bin/env python3
"""Exact sign check for the second central presentation at support one.

Reuses nc-p3's trace constructor.  This checks relations and fixed tensor
basis changes only; no tangent rank, integrability or branch count is tested.
"""
import sympy as sp

import verify_central_pbw_rank_six_tangent as base

PI = (3, 1, 2, 0)
SIGNS = (1, -1, -1, 1)


def pair_change(poly):
    return {(PI[a], PI[b]): sp.expand(SIGNS[b]*coefficient)
            for (a, b), coefficient in poly.items()}


def tensor_change(vector):
    result = sp.zeros(256, vector.cols)
    for word in base.WORDS:
        target = tuple(PI[i] for i in word)
        result[base.INDEX[target], :] = SIGNS[word[1]]*SIGNS[word[3]]*vector[base.INDEX[word], :]
    return result


def scaled(poly, coefficient):
    return {word: coefficient*value for word, value in poly.items()}


def main():
    pd = [{(1, 2): 1, (2, 1): 1, (3, 3): -1},
          {(2, 0): 1, (0, 2): 1}, {(0, 1): 1, (1, 0): 1}]
    pe = [{(1, 2): 1, (2, 1): 1, (0, 0): 1},
          {(2, 0): 1, (0, 2): 1}, {(0, 1): 1, (1, 0): 1}]
    expected_l = [scaled(base.L[0], -1), scaled(pd[2], -1), scaled(pd[1], -1)]
    expected_p = [scaled(pd[0], -1), scaled(base.L[2], -1), scaled(base.L[1], -1)]
    assert [pair_change(poly) for poly in base.L] == expected_l
    assert [pair_change(poly) for poly in pe] == expected_p
    wd, we = base.potential(pd), base.potential(pe)
    assert tensor_change(we) == wd
    assert tensor_change(tensor_change(wd)) == wd

    p, s1, s2, h0, h1, h2, b0, b1, b2 = sp.symbols("p s1 s2 h0 h1 h2 b0 b1 b2")
    family = [{(1, 2): p, (2, 1): 1, (0, 0): 1,
               (3, 0): -h0/2, (0, 3): -h0/2, (3, 3): -b0},
              {(2, 0): p, (0, 2): 1, (1, 1): s1,
               (3, 1): -h1/2, (1, 3): -h1/2, (3, 3): -b1},
              {(0, 1): p, (1, 0): 1, (2, 2): s2,
               (3, 2): -h2/2, (2, 3): -h2/2, (3, 3): -b2}]
    expected = [{(1, 2): -p, (2, 1): -1, (3, 3): 1,
                 (0, 3): -h0/2, (3, 0): -h0/2, (0, 0): -b0},
                {(2, 3): p, (3, 2): -1, (1, 1): -s1,
                 (0, 1): h1/2, (1, 0): -h1/2, (0, 0): -b1},
                {(3, 1): -p, (1, 3): 1, (2, 2): -s2,
                 (0, 2): h2/2, (2, 0): -h2/2, (0, 0): -b2}]
    assert [pair_change(poly) for poly in family] == expected
    u, v = sp.symbols("u v")
    common_d = [dict(poly) for poly in pd]
    common_d[0].update({(0, 0): u, (3, 0): -v/2, (0, 3): -v/2})
    common_subs = {p: 1, s1: 0, s2: 0, h0: -v, h1: 0, h2: 0,
                   b0: u, b1: 0, b2: 0}
    common_e = [{word: sp.sympify(value).subs(common_subs)
                 for word, value in poly.items()} for poly in family]
    assert tensor_change(base.potential(common_e)) == base.potential(common_d)
    print("PASS: six base relation images, scalar +1 trace equality, involution, all nine-parameter relation signs, common two-family trace identity")


if __name__ == "__main__":
    main()
