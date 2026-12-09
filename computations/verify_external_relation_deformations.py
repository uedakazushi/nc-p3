#!/usr/bin/env python3
"""Exact transverse and polynomial-family certificate for supplied AS4 rows.

The JSON input contains six 16-entry `relations` over Q(i,sqrt(2)).
No external relation table is stored. The all-degree standard Koszul AS
property is an input hypothesis, not a conclusion of this calculation.

We normalize each nullspace column by its last nonzero coefficient, take
lexicographic pivot columns, and select the first transverse columns after
the orbit. Schur complements give the full quadratic obstruction map.
A chosen subset is lifted by the lexicographic inverse of the rank-190
linear map. The resulting polynomial tensor is checked in the full rational
function field, not only to a finite jet order. Defaults certify the new
zero-correction witness; indices are zero-based. The script makes no claim
that the entire five-dimensional formal slice is smooth or irreducible.
"""
import argparse
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM
from itertools import product, combinations_with_replacement
K = sp.QQ.algebraic_field(sp.I, sp.sqrt(2))

def mat(rows):
    return DM([[K.from_sympy(sp.sympify(v)) for v in row] for row in rows], (len(rows), len(rows[0])), K).to_sparse()

def mk(rows):
    return DM(rows, (len(rows), len(rows[0])), K).to_sparse()

def sub(M, rs, cs):
    return M.extract(list(rs), list(cs))

def cols(M, cs):
    return sub(M, range(M.shape[0]), cs)

def piv(M):
    return list(M.rref()[1])

def null(M):
    N = M.nullspace().transpose()
    ls = N.to_list()
    nc = N.shape[1]
    pivots = [next((row[j] for row in reversed(ls) if row[j])) for j in range(nc)]
    return mk([[row[j] / pivots[j] for j in range(nc)] for row in ls])

def flat(v, order):
    return mk([[v[ix[tuple((q[order.index(j)] for j in range(4)))]] for q in [(a // 4, a % 4, b // 4, b % 4) for b in range(16)]] for a in range(16)])
WORDS = list(product(range(4), repeat=4))
words = WORDS
ix = {q: j for j, q in enumerate(words)}

def certificate(path, family_columns=(1, 2, 3), degree=3):
    words = list(product(range(4), repeat=4))
    ix = {q: j for j, q in enumerate(words)}
    data = json.loads(Path(path).read_text())
    assert len(data['relations']) == 6 and all((len(row) == 16 for row in data['relations']))
    assert degree >= 1 and len(set(family_columns)) == len(family_columns) > 0
    assert all(not sp.sympify(v).has(sp.Float) for row in data['relations'] for v in row)
    R = mat(data['relations'])
    N = null(R)
    assert N.shape == (16, 10)
    eq = []
    Nl = N.to_list()
    for pos in range(3):
        for j in range(10):
            for outer in product(range(4), repeat=2):
                row = [K.zero] * 256
                for a, b in product(range(4), repeat=2):
                    q = (a, b) + outer if pos == 0 else (outer[0], a, b, outer[1]) if pos == 1 else outer + (a, b)
                    row[ix[q]] = Nl[4 * a + b][j]
                eq.append(row)
    W = null(mk(eq))
    assert W.shape == (256, 1)
    w = [v[0] for v in W.to_list()]
    pivot = next((v for v in w if v))
    w = [v / pivot for v in w]
    cuts = []
    for order in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        M = flat(w, order)
        cs = piv(M)
        rs = piv(cols(M, cs).transpose())
        assert len(cs) == 6
        ors = [i for i in range(16) if i not in rs]
        ocs = [i for i in range(16) if i not in cs]
        A = sub(M, rs, cs).inv()
        CB = (sub(M, ors, cs) * A).to_list()
        AB = (A * sub(M, rs, ocs)).to_list()
        U = [[K.zero] * 16 for _ in range(10)]
        V = [[K.zero] * 10 for _ in range(16)]
        for i in range(10):
            U[i][ors[i]] = K.one
            V[ocs[i]][i] = K.one
            for j in range(6):
                U[i][rs[j]] = -CB[i][j]
                V[cs[j]][i] = -AB[j][i]
        L = mk([[U[a][4 * q[order[0]] + q[order[1]]] * V[4 * q[order[2]] + q[order[3]]][b] for q in words] for a, b in product(range(10), repeat=2)])
        cuts.append((order, rs, cs, A, mk(U), mk(V), L))
    L = cuts[0][-1].vstack(cuts[1][-1])
    T = null(L)
    O = mk([[w[ix[q[:slot] + (b,) + q[slot + 1:]]] if q[slot] == a else K.zero for slot, a, b in product(range(4), repeat=3)] for q in words])
    O = cols(O, piv(O))
    selected = [j - O.shape[1] for j in piv(O.hstack(T)) if j >= O.shape[1]]
    S = cols(T, selected)
    Sl = S.to_list()
    pairs = list(combinations_with_replacement(range(S.shape[1]), 2))
    Qs = []
    for order, rs, cs, A, U, V, _ in cuts:
        Ms = [flat([Sl[k][j] for k in range(256)], order) for j in range(S.shape[1])]
        X = [U * cols(M, cs) * A for M in Ms]
        Y = [sub(M, rs, range(16)) * V for M in Ms]
        Q = []
        for i, j in pairs:
            Z = -X[i] * Y[j]
            if i != j:
                Z -= X[j] * Y[i]
            Q.append([v for row in Z.to_list() for v in row])
        Qs.append(mk(Q).transpose())
    C = null(L.transpose()).transpose()
    Q = C * Qs[0].vstack(Qs[1])
    B = O.hstack(S)
    pr = piv(B.transpose())
    inv = sub(B, pr, range(B.shape[1])).inv()
    rot = [w[ix[q[1:] + q[:1]]] for q in words]
    scale = next((rot[j] / w[j] for j in range(256) if w[j]))
    assert all((rot[j] == scale * w[j] for j in range(256)))
    RS = mk([[Sl[ix[q[1:] + q[:1]]][j] / scale for j in range(S.shape[1])] for q in words])
    coeff = inv * sub(RS, pr, range(S.shape[1]))
    assert (B * coeff - RS).is_zero_matrix
    Rot = sub(coeff, range(O.shape[1], B.shape[1]), range(S.shape[1]))
    rotation_polynomial = sp.factor(sum((K.to_sympy(c) * sp.Symbol('z') ** (S.shape[1] - j) for j, c in enumerate(Rot.charpoly()))), extension=sp.I)
    result = {'coefficient_field': 'Q(i,sqrt(2))', 'affine_tangent_dimension': T.shape[1], 'affine_orbit_dimension': O.shape[1], 'transverse_dimension': S.shape[1], 'quadratic_obstruction_rank': len(piv(Q)), 'normalized_rotation_characteristic_polynomial': str(rotation_polynomial)}
    # The involution changes the sign of the specified one-dimensional summand.
    split_index = data.get('split_index', 1)
    assert split_index in range(4)
    even = [j for j, word in enumerate(words) if word.count(split_index) % 2 == 0]
    odd = [j for j in range(256) if j not in even]
    assert all(w[j] == K.zero for j in odd)
    assert sub(S, odd, range(S.shape[1])).is_zero_matrix
    even_tangent = len(even) - len(piv(cols(L, even)))
    odd_tangent = len(odd) - len(piv(cols(L, odd)))
    even_orbit = len(piv(sub(O, even, range(O.shape[1]))))
    odd_orbit = len(piv(sub(O, odd, range(O.shape[1]))))
    pair_words = list(product(range(4), repeat=2))
    even_pairs = [j for j, word in enumerate(pair_words) if word.count(split_index) % 2 == 0]
    odd_pairs = [j for j in range(16) if j not in even_pairs]
    block_ranks = []
    for order, *_ in cuts:
        matrix = flat(w, order)
        assert sub(matrix, even_pairs, odd_pairs).is_zero_matrix
        assert sub(matrix, odd_pairs, even_pairs).is_zero_matrix
        block_ranks.append([len(piv(sub(matrix, rows, rows))) for rows in (even_pairs, odd_pairs)])
    result['parity'] = {'split_index': split_index, 'ambient_even': len(even), 'ambient_odd': len(odd), 'tangent_even': even_tangent, 'tangent_odd': odd_tangent, 'orbit_even': even_orbit, 'orbit_odd': odd_orbit, 'all_transverse_columns_even': True, 'adjacent_even_odd_ranks': block_ranks}
    assert Q.is_zero_matrix and (L * O).is_zero_matrix
    assert all((0 <= j < S.shape[1] for j in family_columns))
    S = cols(S, family_columns)
    lp = piv(L)
    lr = piv(cols(L, lp).transpose())
    Ainv = sub(L, lr, lp).inv()
    n = S.shape[1]
    Sl = S.to_list()
    D = {tuple((int(j == i) for j in range(n))): [r[i] for r in Sl] for i in range(n)}

    def add(A, B, sign=1):
        C = dict(A)
        for m, v in B.items():
            C[m] = C[m] + v * sign if m in C else v * sign
        return {m: v for m, v in C.items() if not v.is_zero_matrix}

    def mul(A, B, degree):
        C = {}
        for m, M in A.items():
            for q, N in B.items():
                mn = tuple((a + b for a, b in zip(m, q)))
                if sum(mn) > degree:
                    continue
                V = M * N
                C[mn] = C[mn] + V if mn in C else V
        return C
    for jet_degree in range(2, degree + 1):
        Fs = []
        for order, rs, cs, A, U, V, _ in cuts:
            Ms = {m: flat(v, order) for m, v in D.items()}
            X = {m: U * cols(M, cs) * A for m, M in Ms.items()}
            Y = {m: sub(M, rs, range(16)) * V for m, M in Ms.items()}
            Z = {m: sub(M, rs, cs) * A for m, M in Ms.items()}
            power = X
            F = {}
            for k in range(jet_degree - 1):
                F = add(F, mul(power, Y, jet_degree), K((-1) ** (k + 1)))
                power = mul(power, Z, jet_degree - 1)
            Fs.append({m: v for m, v in F.items() if sum(m) == jet_degree})
        monomials = sorted(set(Fs[0]) | set(Fs[1]))
        cancels = {}
        for m in monomials:
            f = mk([[v] for Q in Fs for row in Q.get(m, DM.zeros((10, 10), K)).to_list() for v in row])
            sol = -Ainv * sub(f, lr, [0])
            assert (f + cols(L, lp) * sol).is_zero_matrix
            row = [K.zero] * 256
            for j, col in enumerate(lp):
                row[col] = sol.to_list()[j][0]
            if any(row):
                cancels[m] = row
        D.update(cancels)
    ts = sp.symbols('t0:' + str(n))
    F = K.frac_field(*ts)
    tensor = [K.to_sympy(c) + sum((K.to_sympy(row[j]) * sp.prod((t ** e for t, e in zip(ts, m))) for m, row in D.items())) for j, c in enumerate(w)]
    for order in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        rows = [[F.from_sympy(tensor[ix[tuple((q[order.index(j)] for j in range(4)))]]) for q in [(a // 4, a % 4, b // 4, b % 4) for b in range(16)]] for a in range(16)]
        M = DM(rows, (16, 16), F).to_sparse()
        rank = len(M.rref()[1])
        assert rank == 6
    assert len(piv(O.hstack(S))) == O.shape[1] + n
    result.update(polynomial_family_parameters=n, polynomial_family_degree=degree, adjacent_generic_ranks=[6, 6], affine_orbit_plus_family_differential_rank=O.shape[1] + n)
    return result
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--family-columns', type=int, nargs='+', default=[1, 2, 3])
    parser.add_argument('--degree', type=int, default=3)
    args = parser.parse_args()
    print(json.dumps({'status': 'PASS', **certificate(args.input, args.family_columns, args.degree)}, indent=2))
