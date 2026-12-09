#!/usr/bin/env python3
"""Public matrix-Ore zero-derivation family and its quantum intersection curve.

Exact identities over Q(t), Q(a,i), and Q[a]/(a^4+1).  No external coefficient
table is used.  All-degree AS and regularity of the family use the separately
proved matrix-Ore theorem, not these finite relation comparisons.
"""
from itertools import combinations, permutations
import json
import sympy as sp

PAIRS = list(combinations(range(4), 2))
TRIPLES = list(combinations(range(4), 3))
t, a, e = sp.symbols('t a e', nonzero=True)


def complete(values):
    q = dict(zip(PAIRS, map(sp.sympify, values)))
    return {**q, **{(j, i): 1/v for (i, j), v in q.items()}}


def faces(q):
    return [sp.cancel(q[i,j]*q[j,k]*q[k,i]) for i,j,k in TRIPLES]


def moved_faces(q, permutation):
    return [sp.cancel(q[permutation[i],permutation[j]] *
                      q[permutation[j],permutation[k]] *
                      q[permutation[k],permutation[i]]) for i,j,k in TRIPLES]


def verify_curve():
    curve = complete([1, 1, 1, t, 1/t, -1/t])
    assert faces(curve) == [t, 1/t, -1/t, -t]
    permitted = {t, -t, 1/t, -1/t}
    witnesses = {}
    for permutation in permutations(range(4)):
        values = moved_faces(curve, permutation)
        u = values[0]
        # The first face bounds possible identifications at EVERY t != 0.
        assert u in permitted
        target = [u, 1/u, -1/u, -u]
        if all(sp.cancel(v-w) == 0 for v,w in zip(values,target)):
            witnesses.setdefault(str(u), permutation)
    assert set(witnesses) == {str(u) for u in permitted}
    # This realizes each of the four possible identifications for every t.
    b = sp.I/a
    ore = complete([1, 1/a, a, 1/b, b, 1/(a*b)])
    assert all(sp.cancel(v-w.subs(t, a/b)) == 0
               for v,w in zip(faces(ore), faces(curve)))
    r = 1/t
    bridge = complete([1, 1/r, 1/r**2, 1, -1/r, 1])
    permutation = (0, 2, 1, 3)
    assert moved_faces(bridge, permutation) == faces(curve)
    scales = [sp.S.One]+[1/bridge[permutation[0],permutation[j]] for j in range(1,4)]
    assert all(sp.cancel(bridge[permutation[i],permutation[j]]-
                         curve[i,j]*scales[i]/scales[j]) == 0 for i,j in PAIRS)
    walsh = complete([1, 1, -sp.I, -sp.I, 1, -1])
    for value in (sp.I, -sp.I):
        assert any(all(sp.simplify(v.subs(t,value)-w) == 0
                       for v,w in zip(faces(curve),moved_faces(walsh,p)))
                   for p in permutations(range(4)))
    # Necessity is immediate from the first face: all Walsh faces are +/- i.
    assert all(sp.expand(v*v+1) == 0 for p in permutations(range(4))
               for v in moved_faces(walsh,p))
    return {'curve_identification_witnesses': witnesses,
            'bridge_permutation': permutation, 'bridge_diagonal': list(map(str,scales))}


def relation_matrix(sigma):
    rows = []
    def row(terms):
        r = sp.zeros(1,16)
        for (i,j), value in terms.items():
            r[0,4*i+j] += value
        rows.append(r)
    row({(1,0):1,(0,1):-1})
    for letter, matrix in ((2,sigma),(3,sigma.inv())):
        for j in range(2):
            terms = {(letter,j):sp.S.One}
            terms.update({(i,letter):-matrix[i,j] for i in range(2)})
            row(terms)
    row({(3,2):1,(2,3):-sigma.det()})
    return sp.Matrix.vstack(*rows)


def cyclotomic(value):
    numerator, denominator = sp.fraction(sp.cancel(value))
    modulus = a**4+1
    return sp.rem(numerator*sp.invert(denominator,modulus,a),modulus,a)


def verify_jordan():
    sigma = a*sp.Matrix([[1,0],[1,1]])
    source = relation_matrix(sigma)
    for xi in (sp.S.One,-sp.S.One,a*a,-a*a):
        # Right twist: R -> (id tensor phi^{-1})R, phi=(1,1,xi^{-1},xi).
        inverse = [1,1,xi,1/xi]
        transformed = source*sp.diag(*[inverse[j] for i in range(4) for j in range(4)])
        target = relation_matrix(xi*sigma)
        for j in range(6):
            # Leading yx coefficient is xi, all other leading coefficients 1.
            scalar = xi if j == 5 else 1
            assert all(cyclotomic(v) == 0 for v in transformed[j,:]-scalar*target[j,:])
    deformation = sp.Matrix([[a+e,0],[a,a*a/(a+e)]])
    assert sp.cancel(deformation.det()-a*a) == 0
    assert deformation.subs(e,0) == sigma
    discriminant = sp.factor(deformation.trace()**2-4*deformation.det())
    assert sp.cancel(discriminant-e*e*(2*a+e)**2/(a+e)**2) == 0
    # Conjugation by diag(1,z) contracts the nilpotent term to zero.
    z = sp.symbols('z', nonzero=True)
    contracted = sp.diag(1,z)*sigma*sp.diag(1,1/z)
    assert contracted.subs(z,0) == a*sp.eye(2)
    return {'fixed_determinant_deformation_discriminant': str(discriminant),
            'four_cyclotomic_twists': 'PASS', 'Jordan_contraction': 'PASS'}


if __name__ == '__main__':
    print(json.dumps({'curve': verify_curve(), 'Jordan': verify_jordan(),
                      'status':'PASS'},indent=2))
