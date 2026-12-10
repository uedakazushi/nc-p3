#!/usr/bin/env python3
"""Compare a supplied cyclic family with the public two-unit tensor family.

Input: tensor (256 coefficients, source order b0,b1,c,d) and parameters
(three names in order alpha,p,w). External source coefficients are never
stored here. The identity is over Q(i)(alpha,p,w), before imposing
w*(alpha^4+6alpha^2+1)=0. Source AS and exhaustiveness are external inputs.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_ore_two_unit_face_layer import background, root_corrections


def certificate(data):
    assert len(data['parameters']) == 3
    alpha, p, w = parameters = tuple(sp.Symbol(n) for n in data['parameters'])
    assert len(set(parameters)) == 3
    local = {str(t): t for t in parameters} | {'I': sp.I}
    tensor = [sp.cancel(sp.sympify(v, locals=local)) for v in data['tensor']]
    assert len(tensor) == 256
    allowed = sp.Poly(alpha * (alpha**2 - 1) * (alpha**2 + 1),
                      *parameters, domain=sp.QQ_I)
    for value in tensor:
        assert not value.has(sp.Float) and value.free_symbols <= set(parameters)
        denominator = sp.Poly(sp.denom(value), *parameters, domain=sp.QQ_I)
        while denominator.total_degree():
            common = denominator.gcd(allowed)
            assert common.total_degree(), denominator
            denominator = denominator.exquo(common)
    words = list(product(range(4), repeat=4))
    index = {q: j for j, q in enumerate(words)}
    assert all(sp.cancel(v - tensor[index[q[1:] + q[:1]]]) == 0
               for q, v in zip(words, tensor))
    h = [1, 1, sp.I, sp.I]
    perm = [0, 3, 1, 2]
    moved = [0] * 256
    for q, v in zip(words, tensor):
        moved[index[tuple(perm[i] for i in q)]] = sp.cancel(
            v / sp.prod(h[i]**j for j, i in enumerate(q)))
    beta = -sp.I * (alpha - 1) / (alpha + 1)
    scale = sp.I * (alpha - 1)**2
    P = -sp.I * (alpha**2 + 2*alpha*p + 1) / (alpha*(alpha - 1)**2)
    Q = (alpha + 1)**2 / (alpha*(alpha - 1)**2)
    Y = -2*sp.I*w*(alpha + 1)**2 / (alpha - 1)**4
    base = background(beta)
    first, second = root_corrections(beta)
    middle = {(1, 2, 1, 2): beta**2, (2, 1, 2, 1): beta**2}
    for q, v in zip(words, moved):
        target = base.get(q, 0) + P*first.get(q, 0) + Q*second.get(q, 0) + Y*middle.get(q, 0)
        assert sp.cancel(v - scale*target) == 0, q
    delta = alpha**4 + 6*alpha**2 + 1
    assert sp.cancel(beta**4 + 1 - 2*delta/(alpha + 1)**4) == 0
    assert sp.cancel(beta**8 - 1 + 16*alpha*(alpha**2 + 1)*delta/(alpha + 1)**8) == 0
    return {'status': 'PASS', 'field': 'Q(i)(alpha,p,w)',
            'all_256_coefficients': True,
            'domain': 'alpha*(alpha^2-1)*(alpha^2+1) != 0',
            'source_constraint_used_only_for_branch_implication': 'w*(alpha^4+6alpha^2+1)=0',
            'source_to_public_order': perm, 'slot_j_change': 'H^(-j), H=diag(1,1,i,i)',
            'scale': str(scale), 'beta': str(beta), 'P': str(P), 'Q': str(Q), 'Y': str(Y),
            'nonresonant_branch': 'w=0, beta^8!=1, Q!=0',
            'resonant_branch': 'beta^4=-1, public chart B with C=X=Z=0',
            'scope': 'Exact identity and parameter coverage. All-degree source AS, target component membership and exhaustive recovery are separate mathematical inputs.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(Path(args.input).read_text())), indent=2))
