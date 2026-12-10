#!/usr/bin/env python3
"""Finite-jet witness for the rank17 completion open at a smooth frame.

The exact base rank is checked over a number field. A good-prime Schur jet
with all equations checked witnesses a NONZERO minor, not an all-order
vanishing identity. Smoothness of the characteristic-zero fourteen-dimensional
frame is a separate input from the manuscript.
"""
import argparse
from itertools import product
import json
from pathlib import Path

from flint import nmod_mat
import sympy as s
from verify_external_four_fixed_completion import (
    WORDS, INDEX, A, B, universal_cross_space, certificate)


def verify(data, order=3):
    exact = certificate(data)
    if exact['linear_rank'] == 17:
        return {'status': 'PASS', 'exact_base_rank': 17, 'already_in_open': True}
    assert exact['linear_rank'] == 16
    prime = data.get('prime', 97)
    assert s.isprime(prime) and prime > 3
    residues = {s.sympify(k): s.Integer(v) for k, v in
                data.get('root_residues', {'I': 22}).items()}
    for raw in data.get('extensions', ['I']):
        root = s.sympify(raw)
        x = s.Symbol('x')
        value = root.subs(residues, simultaneous=True)
        assert value.is_Integer and int(s.minpoly(root, x).subs(x, value)) % prime == 0
    w = list(map(s.sympify, data['tensor']))
    for slot, raw in enumerate(data.get('slot_bases', [])):
        base = s.Matrix(raw).applyfunc(s.sympify)
        w = [s.expand(sum(base[q[slot], j]*w[INDEX[q[:slot]+(j,)+q[slot+1:]]]
                          for j in range(4))) for q in WORDS]

    def reduce(value):
        value = s.cancel(value.subs(residues, simultaneous=True))
        assert value.is_Rational
        return int(s.numer(value))*pow(int(s.denom(value)), -1, prime) % prime

    w = list(map(reduce, w))
    reps = [q for q in WORDS if q <= q[2:]+q[:2]
            and all(q[j] != q[(j+1) % 4] for j in range(4))]
    frame = nmod_mat([[int(q == r or q == r[2:]+r[:2]) for r in reps]
                      for q in WORDS], prime)

    def sub(m, rr, cc):
        return nmod_mat([[int(m[i, j]) for j in cc] for i in rr], prime)

    def piv(m):
        ref, rank = m.rref()
        return [next(j for j in range(ref.ncols()) if ref[i, j]) for i in range(rank)]

    def cut(values, reverse=False):
        return nmod_mat(16, 16, [values[INDEX[c, b, a, d]] if reverse
                                else values[INDEX[a, b, c, d]] for a, b, c, d in WORDS], prime)

    def full(values):
        return [values[reps.index(min(q, q[2:]+q[:2]))]
                if all(q[j] != q[(j+1) % 4] for j in range(4)) else 0 for q in WORDS]

    def conv(left, right, degree):
        out = nmod_mat(left[0].nrows(), right[0].ncols(), prime)
        for j in range(degree+1):
            out += left[j]*right[degree-j]
        return out

    def inverse(series):
        out = [series[0].inv()]
        for degree in range(1, len(series)):
            value = nmod_mat(series[0].nrows(), series[0].ncols(), prime)
            for j in range(1, degree+1):
                value += series[j]*out[degree-j]
            out.append(-out[0]*value)
        return out

    charts, rows = [], []
    for reverse in (False, True):
        m = cut(w, reverse)
        cc = piv(m)
        rr = piv(sub(m, range(16), cc).transpose())
        assert len(cc) == 6
        charts.append((reverse, rr, cc, [j for j in range(16) if j not in rr],
                       [j for j in range(16) if j not in cc]))
        kernel, dimension = m.nullspace()
        assert dimension == 10
        for i, j in product(range(10), repeat=2):
            rows.append([int(kernel[4*(c if reverse else a)+b, i]
                             * kernel[4*(a if reverse else c)+d, j])
                         for a, b, c, d in WORDS])
    tangent_jacobian = nmod_mat(rows, prime)*frame
    tangent, dimension = tangent_jacobian.nullspace()
    assert dimension == 14
    direction = frame*sub(tangent, range(48), range(14))*nmod_mat(
        [[j+1] for j in range(14)], prime)

    def error(series, degree):
        out = []
        for reverse, rr, cc, other_r, other_c in charts:
            ms = [cut(v, reverse) for v in series]
            aa = [sub(m, rr, cc) for m in ms]
            bb = [sub(m, rr, other_c) for m in ms]
            cc0 = [sub(m, other_r, cc) for m in ms]
            dd = [sub(m, other_r, other_c) for m in ms]
            ai = inverse(aa)
            ca = [conv(cc0, ai, j) for j in range(degree+1)]
            out.extend(map(int, (dd[degree]-conv(ca, bb, degree)).entries()))
        return out

    columns = []
    for j in range(48):
        value = [0]*48
        value[j] = 1
        columns.append(error([w, full(value)], 1))
    jacobian = nmod_mat(columns, prime).transpose()
    cc = piv(jacobian)
    rr = piv(sub(jacobian, range(200), cc).transpose())
    assert len(cc) == 34
    pivot_inverse = sub(jacobian, rr, cc).inv()
    series = [w, list(map(int, direction.entries()))]
    assert not any(error(series, 1))
    for degree in range(2, order+1):
        series.append([0]*256)
        rhs = error(series, degree)
        solved = -pivot_inverse*nmod_mat([[rhs[i]] for i in rr], prime)
        value = [0]*48
        for j, column in enumerate(cc):
            value[column] = int(solved[j, 0])
        series[degree] = full(value)
        assert not any(error(series, degree))
    ds = [sub(cut(v), A, A) for v in series]
    ks = [sub(cut(v)-cut(v, True), A, B) for v in series]
    qs = inverse(ds)
    bases = [nmod_mat([[int(z) % prime for z in row] for row in c.tolist()], prime)
             for c in universal_cross_space()[0]]
    ls = []
    for degree in range(order+1):
        columns = []
        for c in bases:
            value = nmod_mat(6, 6, prime)
            for j in range(degree+1):
                value += ks[j].transpose()*qs[degree-j]*c+c.transpose()*qs[degree-j]*ks[j]
            columns.append(list(map(int, value.entries())))
        ls.append(nmod_mat(columns, prime).transpose())
    cc = piv(ls[0])
    rr = piv(sub(ls[0], range(36), cc).transpose())
    assert len(cc) == 16
    other_r = [j for j in range(36) if j not in rr]
    other_c = [j for j in range(18) if j not in cc]
    aa = [sub(m, rr, cc) for m in ls]
    bb = [sub(m, rr, other_c) for m in ls]
    cs = [sub(m, other_r, cc) for m in ls]
    dd = [sub(m, other_r, other_c) for m in ls]
    ai = inverse(aa)
    ca = [conv(cs, ai, j) for j in range(order+1)]
    witness = None
    for degree in range(order+1):
        value = dd[degree]-conv(ca, bb, degree)
        for j, entry in enumerate(value.entries()):
            if entry:
                witness = {'order': degree, 'entry': j, 'residue': int(entry)}
                break
        if witness is not None:
            break
    assert witness is not None and witness['order'] > 0
    return {'status': 'PASS', 'prime': prime, 'exact_base_rank': 16,
            'frame_jacobian_rank': 34, 'all_200_schur_equations_checked_through': order,
            'rank16_schur_first_nonzero': witness,
            'scope': 'Nonzero rank17-minor jet; smooth characteristic-zero frame is a separate input.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--input', type=Path)
    source.add_argument('--walsh', action='store_true')
    parser.add_argument('--order', type=int, default=3)
    args = parser.parse_args()
    if args.walsh:
        from verify_four_fixed_walsh_anchor import tensor
        data = {'tensor': list(map(str, tensor()[0]))}
    else:
        data = json.loads(args.input.read_text())
    print(json.dumps(verify(data, args.order), indent=2))
