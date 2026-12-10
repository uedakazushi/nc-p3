#!/usr/bin/env python3
"""An exact algebraic curve in the four-fixed-point completion base.

The curve and matrices below are derived from the universal frame equations.
No external top tensor or relation table is stored. Optional --input checks
its P anchor against an external orientation input. Generic AS and component
membership use the existing AS open at P, not these finite identities.
"""
import argparse
from itertools import combinations, product
import json
from pathlib import Path

import sympy as s
from flint import nmod_mat
from sympy.polys.matrices import DomainMatrix as DM

from verify_external_four_fixed_completion import (
    WORDS, INDEX, A, B, universal_cross_space)

x, d, f = s.symbols('a D F')
H = 6084*d**4*f**4 - 2340*d**4*f**3 + 225*d**4*f**2 - 2340*d**3*f**4 - 2266*d**3*f**3 + 45056*d**3*f**2 - 19035*d**3*f + 2025*d**3 + 225*d**2*f**4 + 24*d**2*f**3 - 18750*d**2*f**2 + 47421*d**2*f - 8730*d**2 + 285*d*f**3 + 339*d*f**2 - 6084*d*f + 2340*d - 25*f**3 - 70*f**2 + 2340*f - 6084
parameter = -(6084*d**2*f**5 - 2340*d**2*f**4 + 225*d**2*f**3 - 2340*d*f**5 - 2266*d*f**4 + 55586*d*f**3 + 73710*d*f**2 - 509004*d*f + 94770*d + 225*f**5 + 830*f**4 - 19330*f**3 + 37512*f**2 - 3870*f + 84240)/(5*(14*d*f**4 + 365*d*f**3 - 1872*d*f**2 + 5*f**4 + 14*f**3 - 234*f**2 - 360*f + 2106))


def remainder_after_substitution(expression, substitution, h):
    """Substitute a rational function for x, keeping polynomial arithmetic exact."""
    numerator, denominator = s.fraction(s.cancel(expression))
    nn, dd = map(lambda z: s.Poly(z, d, f, domain=s.QQ),
                 s.fraction(s.cancel(substitution)))
    def homogenize(raw):
        poly = s.Poly(raw, x)
        degree = poly.degree()
        if degree < 0:
            return s.Poly(0, d, f, domain=s.QQ)
        out = s.Poly(0, d, f, domain=s.QQ)
        for (i,), coefficient in poly.terms():
            out += s.Poly(coefficient, d, f, domain=s.QQ)*nn**i*dd**(degree-i)
        return out
    top, bottom = homogenize(numerator), homogenize(denominator)
    assert not bottom.rem(h).is_zero
    return top.rem(h)


def model():
    # h=(5,1,1,1,1,5); the universal Levi-Civita formula fixes all signs.
    edges = list(combinations(range(4), 2))
    hh = [5, 1, 1, 1, 1, 5]
    full_k = s.Matrix(16, 16, [s.LeviCivita(*q)*hh[edges.index(
        tuple(sorted((q[0], q[2]))))] if len(set(q)) == 4 else 0 for q in WORDS])
    k = full_k.extract(A, B)
    upper = (40*d*f*x+26*(81*d+f))/(5*(9*d+f))
    q = s.diag(s.Matrix([[x, 1, 3], [1, 1, 0], [3, 0, -1]]),
               s.Matrix([[upper, 1, -3], [1, d, 0], [-3, 0, f]]))
    cross, zeros = universal_cross_space()
    linear = s.Matrix.hstack(*[s.Matrix(list(k.T*q*z+z.T*q*k)) for z in cross])
    field = s.QQ.frac_field(x, d, f)
    kernel = DM.from_Matrix(linear).convert_to(field).nullspace().to_Matrix()
    assert kernel.rows == 1
    z = sum((coefficient*element for coefficient, element
             in zip(list(kernel), cross)), s.zeros(6))
    scale = z[0, 3]
    z = z.applyfunc(lambda value: s.cancel(value/scale))
    qd, kd, zd = [DM.from_Matrix(m).convert_to(field) for m in (q, k, z)]
    aa = (kd.transpose()*qd*kd).mul(field.one/field(4)).to_Matrix()
    bb = (zd.transpose()*qd*zd).to_Matrix()
    constants = [s.cancel(aa[i, j]) for i, j in zeros]
    squares = [s.cancel(bb[i, j]) for i, j in zeros]
    assert constants[1] == 3
    return q, k, z, linear, constants, squares


def certificate(external=None):
    q, k, z, linear, aa, bb = model()
    hp = s.Poly(H, d, f, domain=s.QQ)
    factors = s.factor_list(hp)[1]
    assert len(factors) == 1 and factors[0][1] == 1
    assert factors[0][0].total_degree() == 8
    point = {x: -26, d: -1, f: 1}
    assert H.subs(point) == 0 and s.cancel(parameter.subs(point)) == -26
    gradient = [s.diff(H, t).subs(point) for t in (d, f)]
    assert gradient == [10944, -19584]
    # Irreducibility over Q and a geometrically smooth Q-point imply
    # geometric irreducibility (conjugate components cannot meet uniquely).
    for a0, b0 in zip(aa, bb):
        assert remainder_after_substitution(3*b0-a0*bb[1], parameter, hp).is_zero
    assert q.subs(point).det() == -324
    anchor_z = z.subs(point)
    assert not any(value.has(s.zoo, s.nan) for value in anchor_z)
    assert s.cancel(bb[1].subs(point)) == s.Rational(16, 3)
    assert all(s.cancel((a0-s.Rational(9, 16)*b0).subs(point)) == 0
               for a0, b0 in zip(aa, bb))
    # A nonzero rank17 minor on H, with every denominator a unit modulo97.
    prime, sample = 97, {x: 1, d: 39, f: 20}
    def reduce(value):
        value = s.cancel(value.subs(sample))
        assert value.is_Rational
        return int(s.numer(value))*pow(int(s.denom(value)), -1, prime) % prime
    assert reduce(H) == 0 and reduce(parameter) == 1
    assert nmod_mat(36, 18, [reduce(v) for v in linear], prime).rank() == 17
    assert reduce(q.det()) and reduce(bb[1])
    comparison = None
    if external is not None:
        w = list(map(s.sympify, external['tensor']))
        for slot, raw in enumerate(external.get('slot_bases', [])):
            base = s.Matrix(raw).applyfunc(s.sympify)
            w = [s.expand(sum(base[word[slot], j]*w[INDEX[
                word[:slot]+(j,)+word[slot+1:]]] for j in range(4))) for word in WORDS]
        even = [s.Rational(1, 4), -6, -6, -18]
        odd = [s.Rational(1, 4), 6, -6, 18]
        w = [s.simplify(-s.Rational(2, 81)*value*s.prod(
            [even, odd, even, odd][j][word[j]] for j in range(4)))
             for word, value in zip(WORDS, w)]
        m = s.Matrix(16, 16, w)
        assert m == m.T
        c = k/2+3*s.I*anchor_z/4
        assert m.extract(A, A) == q.subs(point).inv()
        assert m.extract(A, B) == c
        assert (m.extract(B, B)-c.T*q.subs(point)*c).applyfunc(s.simplify) == s.zeros(6)
        assert all(value == 0 for word, value in zip(WORDS, w)
                   if any(word[j] == word[(j+1) % 4] for j in range(4)))
        comparison = 'PASS: exact external P anchor, z=3i/4'
    # One boundary calculation concerns the base only, not an AS limit.
    boundary = {d: 1, f: -1}
    tangent = -s.diff(H, d).subs(boundary)/s.diff(H, f).subs(boundary)
    n, den = s.fraction(parameter)
    den_derivative = (s.diff(den, d)+tangent*s.diff(den, f)).subs(boundary)
    assert den.subs(boundary) == 0 and den_derivative != 0
    residue = s.cancel(n.subs(boundary)/den_derivative)
    assert tangent == s.Rational(27, 17) and residue == -s.Rational(136, 5)
    # A geometric discrete valuation detects that the completion square is
    # not a square, even after extending the constant field to Qbar.
    ramification = {x: -14, d: -s.Rational(1, 25), f: 5}
    assert H.subs(ramification) == 0
    assert parameter.subs(ramification) == -14
    assert s.denom(parameter).subs(ramification) == -4860
    assert s.diff(H, f).subs(ramification) == -s.Rational(598752, 625)
    f_derivative = -s.diff(H, d).subs(ramification)/s.diff(H, f).subs(ramification)
    a_derivative = s.cancel((s.diff(parameter, d)
                           +f_derivative*s.diff(parameter, f)).subs(ramification))
    assert f_derivative == s.Rational(3125, 154)
    assert a_derivative == s.Rational(125, 22)
    b_derivative = s.cancel((s.diff(bb[1], d)+f_derivative*s.diff(bb[1], f)
                            +a_derivative*s.diff(bb[1], x)).subs(ramification))
    assert bb[1].subs(ramification) == 0 and b_derivative == -s.Rational(500, 77)
    # Hence ord(z^2)=-1, with residue231/500 in the uniformizer D+1/25.
    assert -3/b_derivative == s.Rational(231, 500)
    qq, zz = q.subs(ramification), z.subs(ramification)
    assert qq.det() == -36
    assert not any(value.has(s.zoo, s.nan) for value in zz)
    # After scaling x0 by z and the top by z^-2, the ramification limit is
    # an actual rank-six bisymmetric tensor. It is not an AS boundary.
    dd, ee = qq.inv(), zz.T*qq*zz
    mm = s.zeros(16)
    for ii, i in enumerate(A):
        for jj, j in enumerate(A):
            mm[i, j] = dd[ii, jj]
        for jj, j in enumerate(B):
            mm[i, j] = mm[j, i] = zz[ii, jj]
    for ii, i in enumerate(B):
        for jj, j in enumerate(B):
            mm[i, j] = ee[ii, jj]
    top = list(mm)
    assert all(top[INDEX[a, b, c, e]] == top[INDEX[c, b, a, e]]
               for a, b, c, e in WORDS)
    relations = []
    for shift in range(2):
        values = [top[INDEX[word[-shift:]+word[:-shift] if shift else word]]
                  for word in WORDS]
        cut = DM.from_Matrix(s.Matrix(16, 16, values)).convert_to(s.QQ)
        reduced, pivots = cut.rref()
        assert len(pivots) == 6
        relations.append(reduced.to_Matrix()[:6, :])
    triples = list(product(range(4), repeat=3))
    cubic_dimensions = []
    for parity in range(2):
        rows = []
        for slot in range(2):
            rr = relations[(parity+slot) % 2]
            for relation in range(6):
                for outside in range(4):
                    rows.append([rr[relation, 4*word[slot]+word[slot+1]]
                                 if word[2 if slot == 0 else 0] == outside else 0
                                 for word in triples])
        rank = DM.from_Matrix(s.Matrix(rows)).convert_to(s.QQ).rank()
        cubic_dimensions.append(64-rank)
    assert cubic_dimensions == [21, 21]
    return {'status': 'PASS', 'field': 'Q(D,F)/(H), with quadratic z extension',
            'base_total_degree': 8, 'base_bidegree': [4, 4],
            'irreducible_over_Q': True, 'smooth_rational_point_gradient': list(map(int, gradient)),
            'all_nine_completion_identities_exact': True,
            'generic_linear_rank': 17, 'rank_witness_mod97': [1, 39, 20],
            'anchor': [-26, -1, 1], 'anchor_det_inverse_principal_block': -324,
            'anchor_square': '-9/16', 'external_comparison': comparison,
            'boundary_base_pole_residue': '-136/5',
            'completion_cover_geometrically_integral': True,
            'ramification_base_point': ['-1/25', '5'],
            'completion_square_pole_order': 1, 'completion_square_residue': '231/500',
            'ramification_rank_six_limit_cubic_dimensions': cubic_dimensions,
            'scope': 'Geometrically integral curve and selected completion cover, with a non-AS ramification limit. AS near P uses the known AS open. No Walsh connection or global coverage.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, help='Optional external P orientation JSON.')
    args = parser.parse_args()
    data = json.loads(args.input.read_text()) if args.input else None
    print(json.dumps(certificate(data), indent=2))
