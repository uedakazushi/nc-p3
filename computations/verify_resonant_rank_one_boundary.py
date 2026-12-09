#!/usr/bin/env python3
"""Exact actions for C!=0,Y=q=0 in resonant chart B.

The orbit classification and closures follow from the two torus weights
and the strong-etale slice argument in the paper.  All identities here
hold over Q[a]/(a^4+1), with symbolic parameters.
"""
import json
import sympy as sp
from verify_ore_resonant_double_pair import A_ROOT, PARAMETERS, compact_formula
from verify_resonant_period_two import clean, difference, diagonal, invol, rho, gauge
from collections import defaultdict

a = A_ROOT
p, q, A, B, C, X, Y, Z = PARAMETERS
t, v, b = sp.symbols('t v b', nonzero=True)


def tensor(pv=p, cv=C, xv=X, zv=Z):
    values = {p: pv, q: 0, C: cv, X: xv, Y: 0, Z: zv}
    return clean({w: c.subs(values, simultaneous=True)
                  for w, c in compact_formula('B').items()})


def main():
    original = tensor()
    assert not difference(diagonal(original, [1, C, 1, 1]), tensor(p, 1, C**2*X, Z))
    normal = tensor(p, 1, X, Z)
    assert not difference(diagonal(normal, [1/t, v, 1/v, 1]),
                          tensor(t*p, 1, t*v**2*X, t*Z/v**2))
    assert not difference(invol(normal), tensor(-p, 1, -a**2*Z, a**2*X))
    assert not difference(gauge(normal, [b]*4), normal)
    assert not difference(rho(original), diagonal(original, [1, a, 1/a, 1]))
    # Chart A has at most one y in every word.  Nevertheless use the full
    # four-slot substitution, which is invertible for every coefficient.
    ta = clean({w: c.subs(q, 0) for w, c in compact_formula('A').items()})
    ha = diagonal(ta, [1, a, 1/a, 1])
    coefficients = [a**2*X*(B+a*A*p)/2, X*(B-a*A*p)/2]*2
    changed = defaultdict(lambda: sp.Integer(0))
    for word, value in ha.items():
        terms = {word: value}
        for pos, coefficient in enumerate(coefficients):
            extra = defaultdict(lambda: sp.Integer(0))
            for w, c in terms.items():
                if w[pos] == 2:
                    extra[w[:pos]+(1,)+w[pos+1:]] += coefficient*c
            for w, c in extra.items():
                terms[w] = terms.get(w, 0)+c
        for w, c in terms.items():
            changed[w] += c
    assert not difference(rho(ta), clean(changed))
    # Weights are ordered (p,X,Z); pairwise independent weights determine
    # finite torus stabilizers, while one nonzero coordinate leaves dim1.
    weights = sp.Matrix([[1, 1, 1], [0, 2, -2]])
    ranks = {}
    for name, support in [('zero', []), ('p_only', [0]), ('X_only', [1]),
                          ('XZ_only', [1, 2]), ('pX', [0, 1]), ('pXZ', [0, 1, 2])]:
        rank = weights[:, support].rank() if support else 0
        ranks[name] = {'torus_rank': rank, 'projective_stabilizer_dimension': 3-rank}
    assert [r['projective_stabilizer_dimension'] for r in ranks.values()] == [3,2,2,1,1,1]
    mu = sp.Symbol('mu')
    equation = X*Z-mu*p**2
    transformed = equation.subs({p: t*p, X: t*v**2*X, Z: t*Z/v**2}, simultaneous=True)
    assert sp.expand(transformed-t**2*equation) == 0
    print(json.dumps({'status': 'PASS', 'field': 'Q[a]/(a^4+1)',
                      'normalization': '(C,p,X,Z)->(1,p,C^2*X,Z)',
                      'torus': '(p,X,Z)->(t*p,t*v^2*X,t*v^-2*Z)',
                      'swap': '(p,X,Z)->(-p,-a^2*Z,a^2*X)',
                      'one_shift': 'rho_tilde(T)=diag(1,a,a^-1,1) T',
                      'A_one_shift_gauge': 'y->y+c_j*x, c_even=a^2*X*(B+a*A*p)/2, c_odd=X*(B-a*A*p)/2',
                      'stabilizers': ranks,
                      'scope': 'Exact inputs, not a substitute for the slice and orbit-completeness proof'},
                     separators=(',', ':')))


if __name__ == '__main__':
    main()
