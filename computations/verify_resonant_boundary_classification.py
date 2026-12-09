#!/usr/bin/env python3
"""Exact inputs for all resonant boundary indexed normal forms.

The field is Q[a]/(a^4+1). No numerical sampling or generic specialization:
all tensor identities and allowed coordinate monomials are symbolic.
The strong-etale slice and completeness argument are in the manuscript.
"""
import json
from collections import defaultdict
from itertools import product
import sympy as sp
from verify_ore_resonant_double_pair import A_ROOT, PARAMETERS, compact_formula
from verify_resonant_period_two import clean, difference, diagonal, invol
from verify_resonant_opposite_exclusion import eliminate_field_units

a = A_ROOT
p, q, A, B, C, X, Y, Z = PARAMETERS
b, delta = sp.symbols('b delta')
s, r, alpha, beta = sp.symbols('s r alpha beta', nonzero=True)


def tensor(chart, substitutions):
    return clean({w: c.subs(substitutions, simultaneous=True)
                  for w, c in compact_formula(chart).items()})


def shear(tensor, source, target, coefficients):
    result = defaultdict(lambda: sp.Integer(0))
    for word, value in tensor.items():
        terms = {word: value}
        for pos, coefficient in enumerate(coefficients):
            extra = defaultdict(lambda: sp.Integer(0))
            for w, c in terms.items():
                if w[pos] == source:
                    extra[w[:pos]+(target,)+w[pos+1:]] += coefficient*c
            for w, c in extra.items():
                terms[w] = terms.get(w, 0)+c
        for w, c in terms.items():
            result[w] += c
    return clean(result)


def verify_tensor_actions():
    original = tensor('A', {q: 0})
    target = tensor('A', {q: 0, B: B+2*b*A, C: C+b*B+b*b*A})
    assert not difference(shear(original, 0, 3, [b]*4),
                          shear(target, 2, 1, [0, -a*a*A*b*X]*2))
    original_p0 = tensor('A', {p: 0, q: 0})
    target = tensor('A', {p: 0, q: 0, A: A+b*B+b*b*C, B: B+2*b*C})
    assert not difference(shear(original_p0, 3, 0, [b]*4),
                          shear(target, 2, 1, [0, -a*a*C*b*X]*2))
    transformed = {q: 0, p: r*p/s, A: s*s*A/(alpha*beta),
                   B: s*r*B/(alpha*beta), C: r*r*C/(alpha*beta),
                   X: alpha*alpha*X/(s*r)}
    assert not difference(diagonal(original, [s, alpha, beta, r]), tensor('A', transformed))
    zero_f = tensor('B', {C: 0})
    transformed = {C: 0, p: r*p/s, q: r*q/s,
                   X: alpha*alpha*X/(s*r), Y: alpha*beta*Y/(s*r),
                   Z: beta*beta*Z/(s*r)}
    assert not difference(diagonal(zero_f, [s, alpha, beta, r]), tensor('B', transformed))
    assert not difference(shear(zero_f, 0, 3, [b]*4), zero_f)
    assert not difference(invol(zero_f), tensor('B', {C: 0, p: -p, X: -a*a*Z,
                                                    Y: -Y, Z: a*a*X}))
    invariant = (4*A*C-B*B)/(4*A*A*p*p)
    change = {p: r*p/s, A: s*s*A/(alpha*beta),
              B: s*r*B/(alpha*beta), C: r*r*C/(alpha*beta)}
    assert sp.cancel(invariant.subs(change, simultaneous=True)-invariant) == 0
    assert sp.cancel(invariant.subs({B: B+2*b*A, C: C+b*B+b*b*A}, simultaneous=True)-invariant) == 0
    return {'upper_A_gauge': '(0,-a^2*A*b*X,0,-a^2*A*b*X)',
            'lower_A_p0_gauge': '(0,-a^2*C*b*X,0,-a^2*C*b*X)',
            'zero_F_swap': '(p,q,X,Y,Z)->(-p,q,-a^2*Z,-Y,a^2*X)',
            'nonzero_pA_invariant': '(4*A*C-B^2)/(4*A^2*p^2)'}


def verify_coordinate_monomials():
    weights = [(-1,0,0,1), (2,-1,-1,0), (1,-1,-1,1),
               (0,-1,-1,2), (-1,2,0,-1)]
    lam = (0,1,-2,1)
    degrees = [sum(x*y for x,y in zip(w,lam)) for w in weights]
    assert degrees == [1,1,2,3,1]
    monomials = {w: set() for w in weights}
    for powers in product(range(4), repeat=5):
        if not 0 < sum(x*y for x,y in zip(powers,degrees)) <= 3:
            continue
        w = tuple(sum(powers[j]*weights[j][i] for j in range(5)) for i in range(4))
        if w in monomials:
            monomials[w].add(powers)
    unit = lambda n: tuple(int(j == n) for j in range(5))
    expected = [{unit(0)}, {unit(1)}, {unit(2),(1,1,0,0,0)},
                {unit(3),(1,0,1,0,0),(2,1,0,0,0)}, {unit(4)}]
    assert all(monomials[w] == target for w,target in zip(weights,expected))
    return {'A_allowed_coordinates': ['p','A','B + c*p*A','C + d*p*B + e*p^2*A','X'],
            'proof_input': 'All possible nonlinear corrections are already on X=0, where the literal invariant Ore slice makes them zero.'}


def action_differential(pv, qv, av, bv, cv, xv, yv, zv):
    h00,h01,h10,h11,ex,ey = variables = sp.symbols('h00 h01 h10 h11 ex ey')
    h = sp.Matrix([[h00,h01],[h10,h11]])
    j = sp.Matrix([[0,0],[1,0]])
    values = list(h*(pv*j)-(pv*j)*h)+list(h*(qv*j)-(qv*j)*h)
    values += [(2*h00-ex-ey)*av+h01*bv,
               2*h10*av+(h00+h11-ex-ey)*bv+2*h01*cv,
               h10*bv+(2*h11-ex-ey)*cv,
               (2*ex-h00-h11)*xv, (ex+ey-h00-h11)*yv,
               (2*ey-h00-h11)*zv]
    return sp.Matrix(values).jacobian(variables)


def verify_stabilizer_dimensions():
    rows = []
    forms = [(0,0,0,1),(0,0,1,0),(1,0,0,1),(1,0,1,0),(1,1,0,delta)]
    for eps in [0,1]:
        for name, (pv,av,bv,cv), dimension in zip(
                ['E1','E2','L','M','N_delta'],forms,[3-eps,2-eps,2-eps,1-eps,1-eps]):
            count,residual = eliminate_field_units(action_differential(pv,0,av,bv,cv,eps,0,0),[delta])
            assert residual.is_zero_matrix and 5-count == dimension
            rows.append({'name': name, 'X': eps, 'dimension': dimension})
    profiles = [(0,0,0),(1,0,0),(1,0,1),(0,1,0),(1,1,delta)]
    eta = sp.Symbol('eta')
    for pv,qv,root in [(0,0,'zero'),(1,0,'infinity'),(eta,1,'finite')]:
        for name,(xv,yv,zv),base_dimension in zip(
                ['0','x','xz','m','lambda'],profiles,[5,4,3,4,3]):
            count,residual = eliminate_field_units(action_differential(pv,qv,0,0,0,xv,yv,zv),[eta,delta])
            dimension = base_dimension-(0 if root == 'zero' else 2)
            assert residual.is_zero_matrix and 5-count == dimension
            rows.append({'root': root, 'G_profile': name, 'dimension': dimension})
    return rows


def main():
    print(json.dumps({'status': 'PASS', 'field': 'Q[a]/(a^4+1)',
                      'actions': verify_tensor_actions(),
                      'coordinate_monomials': verify_coordinate_monomials(),
                      'stabilizers': verify_stabilizer_dimensions(),
                      'scope': 'Exact finite inputs; orbit completeness and cross-chart gluing are proved separately in TeX.'},
                     separators=(',', ':')))


if __name__ == '__main__':
    main()
