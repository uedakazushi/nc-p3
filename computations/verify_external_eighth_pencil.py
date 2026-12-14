"""Residual repeated eighth roots. Supply the two JSON inputs of
verify_external_opposite_symmetry.py as --finite PATH --infinity PATH.
No external table is stored. All comparisons are over Q(a), a^4=-1, or
its polynomial ring. The monomial test gives upper bounds, not existence.
"""
import argparse
import json
from itertools import combinations_with_replacement, permutations, product
from math import lcm, prod
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.matrices import DomainMatrix
from verify_external_opposite_symmetry import certificate

a, lam, z = sp.symbols('a lam z')
K = sp.QQ.algebraic_field(sp.CRootOf(z**4+1, 0))
F = K.poly_ring(lam)
A = F.new(K.unit)
L = F.gens[0]
words = list(product(range(4), repeat=4))
pairs = list(combinations_with_replacement(range(4), 2))


def monomial_bound(b, value, powers=(3, 1)):
    if value == -1:
        # New coordinates are the linear factors of the two quadrics.
        for slot in range(4):
            out = {}
            for q in words:
                i = q[slot]
                j = i - i % 2
                def term(k):
                    return b[q[:slot]+(k,)+q[slot+1:]]
                out[q] = term(j) + (-1)**i*K.unit**powers[j // 2]*term(j+1)
            b = out
    supp = [q for q in words if b[q]]
    M = sp.Matrix([[q[r::2].count(i) for r in range(2) for i in range(1, 4)]
                   + [1] for q in supp])
    diagonal = list(map(abs, smith_normal_form(M, domain=sp.ZZ).diagonal()))
    assert diagonal == [1]*6 + [2 if value == -1 else 4]
    relations = []
    for u in M.T.nullspace():
        d = lcm(*(int(x.q) for x in u))
        relations.append([int(x*d) for x in u])
    P = [p for p in permutations(range(4)) if p[0]//2 == p[1]//2
         and (value == -1 or p[0] < 2)]
    count = remaining = 0
    for g, h in product(P, repeat=2):
        dest = [(g[i], h[j], g[k], h[l]) for i, j, k, l in supp]
        if not all(b[q] for q in dest):
            continue
        count += 1
        ratio = [b[q]/b[p] for p, q in zip(supp, dest)]
        if all(prod((r**e for r, e in zip(ratio, rel)), start=K.one) == K.one
               for rel in relations):
            remaining += 1
    assert (len(supp), count, remaining) == {
        0: (36, 1, 1), None: (48, 1, 1), -1: (32, 8, 2), 1: (40, 2, 1)
    }[value]
    assert remaining*prod(diagonal) == 4
    return [len(supp), count, remaining, int(prod(diagonal))]


def projected_forms(w, finite):
    """Identify the intrinsic square chart and certify both projection ranks."""
    from itertools import combinations
    i = A**2
    zero = F.zero
    for first in (0, 2):
        U, V = [first, first+1], [2-first, 3-first]
        columns = list(product(U, V)) + list(product(V, U))
        rows = list(product(U, repeat=2))
        R = DomainMatrix([[w[r+c] for c in columns] for r in rows], (4, 8), F)
        assert R.rank() == 3
        gcd = zero
        for r in combinations(range(4), 3):
            for c in combinations(range(8), 3):
                gcd = gcd.gcd(R.extract(r, c).det())
        assert gcd.monic() == (L-1 if finite and first else F.one)
        if finite:
            assert R.applyfunc(lambda v: F.new(v.evaluate(0, K.one)), F).rank() == (2 if first else 3)
    U = (2,3) if finite else (3,2)
    def value(s):
        return tuple(w[tuple(U[int(t)] for t in s)+(k,)] for k in range(2))
    assert all(value(s) == (zero,zero) for s in ('011','110','111'))
    b,c,d,e = map(value, ('001','010','100','101'))
    def det(v,t):
        return v[0]*t[1]-v[1]*t[0]
    assert det(b,e) and b == tuple(-g for g in d)
    if finite:
        assert det(c,e).monic() == L+1
        assert det(b,e).monic() == L-1
        assert tuple((1+L)*g for g in d) == tuple(i*(1-L)*g for g in c)
        assert all(g.evaluate(0,-K.one) == K.zero for g in c)
    else:
        assert det(c,e) and d == tuple(-i*g for g in c)


def verify(data, finite):
    assert data['parameters'] == (['lam'] if finite else [])
    assert data['nakayama_exponents'] == [1, 1, 5, 5]
    assert data.get('cyclotomic_order', 8) == 8
    assert not any(data.get(k) for k in ('pre_basis', 'klein_cocycle', 'slot_bases'))
    assert certificate(data)['generic_adjacent_and_opposite_ranks'] == [6, 6, 8]
    def parse(x, r=1):
        return sum((int(c)*A**(i*r)*L**j for (i, j), c in
                    sp.Poly(sp.sympify(x), a, lam, domain=sp.ZZ).terms()), F.zero)
    w = dict(zip(words, map(parse, data['tensor'])))
    projected_forms(w, finite)
    d = list(map(parse, data['opposite_diagonal']))
    i = A**2
    assert d == ([-i, i, -F.one, F.one] if finite else [i, -i, -F.one, F.one])
    assert all(sum(x >= 2 for x in q) % 2 for q in words if w[q])
    H = [F.one, -F.one, -i, i]
    character = {prod((H[x] for x in q), start=F.one) for q in words if w[q]}
    assert len(character) == 1
    for r, power, exps in ([(3, 1, (0, 6, 0, 6)), (5, 2, (0, 4, 0, 4))]
                           if finite else [(3, -1, (0, 6, 6, 0)), (5, 2, (0, 4, 4, 0))]):
        for q, c in zip(words, data['tensor']):
            twist = prod((A**exps[x]*H[x]**((-j*power) % 4)
                          for j, x in enumerate(q)), start=F.one)
            assert twist*w[q] == parse(c, r)
    b = {q: w[q]*d[q[2]]*d[q[3]] for q in words}
    C = DomainMatrix([[b[x, y, u, v] for y, v in pairs]
                      for x, u in pairs], (10, 10), F)
    Q = [[F.zero]*10 for _ in range(2)]
    if finite:
        Q[0][0], Q[0][4], Q[0][8] = L-1, i*(L-1), -A*(L+1)
        Q[1][1], Q[1][7], Q[1][9] = L+1, -A**3, A*L
        for indices, expected in [((0, 7), 4*(L-1)**2), ((7, 8), 4*i*(L+1)**2)]:
            J = [j for j in range(10) if j not in indices]
            assert C.extract(J, J).det() == expected
    else:
        Q[0][0], Q[0][4], Q[0][8] = F.one, i, -A
        Q[1][1], Q[1][9] = F.one, -A**3
        assert C.extract(range(8), range(8)).det() == 4*i
    B = DomainMatrix(Q, (2, 10), F)
    assert (B*C).is_zero_matrix and (C*B.transpose()).is_zero_matrix
    return {str(v) if finite else 'infinity': monomial_bound(
        {q: c.evaluate(0, K.convert(v or 0)) for q, c in b.items()}, v)
        for v in ([0, -1, 1] if finite else [None])}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--finite', required=True)
    parser.add_argument('--infinity', required=True)
    args = parser.parse_args()
    for flag, path in [(True, args.finite), (False, args.infinity)]:
        print(verify(json.loads(Path(path).read_text()), flag))
    print('PASS: projection charts, both twists, opposite rank eight, both pencils and four stabilizer bounds')
