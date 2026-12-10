#!/usr/bin/env python3
"""Orientation certificate on the four-fixed-point rank-six chart.

Input is an external exact tensor, optional four slot bases, a number field
given by extensions, and a checked prime/root specialization. No source
coefficient table is retained. This checks linear algebra and tangent
functionals; AS regularity and smoothness are separate mathematical inputs.
"""
import argparse
from itertools import product, combinations
import json
from pathlib import Path

from flint import nmod_mat
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM

WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}
ROWS = [1, 2, 3, 4, 8, 12]
COLS = [6, 7, 9, 11, 13, 14]


def certificate(data):
    extensions = [s.sympify(v) for v in data.get('extensions', ['I'])]
    assert len(extensions) == 1  # one primitive generator makes the reduction well-defined
    field = s.QQ.algebraic_field(*extensions)
    w = [field.from_sympy(s.sympify(v)) for v in data['tensor']]
    assert len(w) == 256
    for slot, raw in enumerate(data.get('slot_bases', [])):
        matrix = s.Matrix(raw).applyfunc(s.sympify)
        assert matrix.shape == (4, 4)
        basis = DM.from_Matrix(matrix).convert_to(field)
        assert basis.det()
        b = basis.to_list()
        out = [field.zero] * 256
        for q, value in zip(WORDS, w):
            for j in range(4):
                out[INDEX[q[:slot] + (j,) + q[slot+1:]]] += b[j][q[slot]] * value
        w = out
    assert len(data.get('slot_bases', [])) in (0, 4)
    assert all(w[INDEX[q]] == w[INDEX[q[2:] + q[:2]]] for q in WORDS)
    assert all(not value for q, value in zip(WORDS, w)
               if any(q[j] == q[(j+1) % 4] for j in range(4)))
    other = [w[INDEX[c, b, a, d]] for a, b, c, d in WORDS]
    def exact(values):
        return DM.from_Matrix(s.Matrix(16, 16, [field.to_sympy(v) for v in values])).convert_to(field)
    m, n = exact(w), exact(other)
    assert m == m.transpose() and n == n.transpose()
    assert len(m.rref()[1]) == len(n.rref()[1]) == 6
    d, c, f = (m.extract(ROWS, ROWS), m.extract(ROWS, COLS), n.extract(ROWS, COLS))
    assert d == n.extract(ROWS, ROWS) and m.extract(COLS, COLS) == n.extract(COLS, COLS)
    assert d.det()
    assert m.extract(COLS, COLS) == c.transpose() * d.inv() * c
    assert n.extract(COLS, COLS) == f.transpose() * d.inv() * f
    dc, df = c.det(), f.det()
    assert dc + df == field.zero
    prime = data['prime']
    assert s.isprime(prime) and prime > 3
    residues = {s.sympify(k): s.Integer(v) for k, v in data['root_residues'].items()}
    for extension in extensions:
        x = s.Symbol('x')
        minimum = s.minpoly(extension, x)
        residue = extension.subs(residues, simultaneous=True)
        assert residue.is_Integer and int(minimum.subs(x, residue)) % prime == 0
    def reduce(value):
        a = s.cancel(field.to_sympy(value).subs(residues, simultaneous=True))
        assert a.is_Rational
        return int(s.numer(a)) * pow(int(s.denom(a)), -1, prime) % prime
    wm, wn = list(map(reduce, w)), list(map(reduce, other))
    mm, nn = nmod_mat(16, 16, wm, prime), nmod_mat(16, 16, wn, prime)
    def sub(a, rr, cc):
        return nmod_mat([[int(a[i, j]) for j in cc] for i in rr], prime)
    dd, cc, ff = sub(mm, ROWS, ROWS), sub(mm, ROWS, COLS), sub(nn, ROWS, COLS)
    assert dd.det() and mm.rank() == nn.rank() == 6
    reps = [q for q in WORDS if q <= q[2:]+q[:2]
            and all(q[j] != q[(j+1) % 4] for j in range(4))]
    assert len(reps) == 48
    basis = nmod_mat([[int(q == r or q == r[2:]+r[:2]) for r in reps]
                      for q in WORDS], prime)
    rows = []
    for cut, reverse in ((mm, False), (nn, True)):
        kernel, dimension = cut.nullspace()
        assert dimension == 10
        for j, k in product(range(10), repeat=2):
            rows.append([int(kernel[4*(c if reverse else a)+b, j]
                             * kernel[4*(a if reverse else c)+d, k])
                         for a, b, c, d in WORDS])
    jacobian = nmod_mat(rows, prime) * basis
    rank = jacobian.rank()
    def cofactors(a):
        return [[(-1)**(i+j) * int(sub(a, [r for r in range(6) if r != i],
                      [r for r in range(6) if r != j]).det()) % prime
                 for j in range(6)] for i in range(6)]
    cofc, coff = cofactors(cc), cofactors(ff)
    gradients = [[], []]
    for column in range(48):
        dw = [int(basis[j, column]) for j in range(256)]
        dm = nmod_mat(16, 16, dw, prime)
        dn = nmod_mat(16, 16, [dw[INDEX[c, b, a, d]] for a, b, c, d in WORDS], prime)
        a = sum(cofc[i][j]*int(dm[ROWS[i], COLS[j]]) for i, j in product(range(6), repeat=2))
        b = sum(coff[i][j]*int(dn[ROWS[i], COLS[j]]) for i, j in product(range(6), repeat=2))
        gradients[0].append((a-b) % prime)
        gradients[1].append((a+b) % prime)
    ranks = [nmod_mat(jacobian.tolist()+[g], prime).rank() for g in gradients]
    assert rank == 34 and ranks == [35, 34]
    differences = mm-nn
    h = []
    for a, c0 in combinations(range(4), 2):
        b, d0 = (j for j in range(4) if j not in (a, c0))
        h.append(int(differences[4*a+b, 4*c0+d0]))
    assert all(h)
    block_dets = []
    for a, b in ((0, 1), (0, 2), (0, 3)):
        c0, d0 = (j for j in range(4) if j not in (a, b))
        block_dets.append(int(sub(differences, [4*a+b, 4*b+a],
                                   [4*c0+d0, 4*d0+c0]).det()))
    assert block_dets[0] == 0 and all(block_dets[1:])
    return {'status': 'PASS', 'field': str(field), 'prime': prime,
            'exact_two_rank_six_schur_identities': True,
            'exact_det_C_plus_det_F_zero': True,
            'exact_det_C_nonzero': bool(dc),
            'modular_determinants_D_C_F': [int(a.det()) for a in (dd, cc, ff)],
            'frame_jacobian_rank': rank, 'minus_plus_augmented_ranks': ranks,
            'all_six_difference_coefficients_are_units': True,
            'complementary_difference_block_determinants': block_dets,
            'scope': 'Exact orientation identity and checked tangent functional; no AS or ambient-component inference.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(args.input.read_text())), indent=2))
