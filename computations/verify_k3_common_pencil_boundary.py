"""Exact finite-field certificates for the K3 common-pencil boundary.

The all-parameter construction is the Koszul cohomology calculation in the
manuscript. One good reduction certifies nonempty characteristic-zero open
conditions; it does not classify every smooth slice or certify AS regularity.
Run with the existing nc-p3 Python environment and Singular on PATH.
"""
import json
import re
import subprocess
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from verify_determinantal_marked_slice import matrix, null_columns, smooth_quartic, PRIME
from verify_klein_elliptic_completion import rational_example


def koszul_cohomology(t):
    pairs = list(combinations(range(4), 2))
    triples = list(combinations(range(4), 3))
    first = np.zeros((16, 24), dtype=np.int64)
    second = np.zeros((24, 16), dtype=np.int64)
    for j, pair in enumerate(pairs):
        for z, k in enumerate(pair):
            remaining = pair[1-z]
            for a in range(4):
                for b in range(4):
                    first[b*4+remaining, a*6+j] += (-1)**z*t[a, b, k]
    for j, triple in enumerate(triples):
        for z, k in enumerate(triple):
            remaining = tuple(h for h in triple if h != k)
            for a in range(4):
                for b in range(4):
                    second[b*6+pairs.index(remaining), a*4+j] += (-1)**z*t[a, b, k]
    first %= PRIME
    second %= PRIME
    assert matrix(first).rank() == matrix(second).rank() == 16
    kernel = null_columns(matrix(first))
    quotient = null_columns(matrix(second).transpose()).T
    assert kernel.shape == (24, 8) and quotient.shape == (8, 24)
    return kernel, quotient


def minor_certificate(data, size):
    cols = []
    for j in range(data.shape[1]):
        if matrix(data[:, cols+[j]]).rank() > len(cols):
            cols.append(j)
    assert len(cols) == size
    rows = []
    for i in range(data.shape[0]):
        if matrix(data[np.ix_(rows+[i], cols)]).rank() > len(rows):
            rows.append(i)
    determinant = int(matrix(data[np.ix_(rows, cols)]).det()) % PRIME
    assert len(rows) == size and determinant
    return {'rows': rows, 'columns': cols, 'determinant_mod_p': determinant}


def boundary_normal(t, kernel, quotient):
    def multiply(c):
        return quotient @ np.kron(c.T, np.eye(6, dtype=np.int64)) @ kernel % PRIME

    assert all(not multiply(t[:, :, j]).any() for j in range(4))
    basis, span = [], []
    for a in range(4):
        for b in range(4):
            c = np.zeros((4, 4), dtype=np.int64)
            c[a, b] = 1
            v = multiply(c).flatten()
            if matrix(span+[v]).rank() > len(span):
                basis.append(c)
                span.append(v)
    assert len(basis) == 12
    pencil = []
    for b in (0, 1):
        c = np.zeros((4, 4), dtype=np.int64)
        c[0, b] = 1
        pencil.append(c)
    full = np.vstack([multiply(c) for c in pencil])
    assert matrix(full).rank() == 6
    right = null_columns(matrix(full))
    left = null_columns(matrix(full).transpose()).T
    span = [multiply(c).flatten() for c in pencil]
    complement = []
    for c in basis:
        v = multiply(c).flatten()
        if matrix(span+[v]).rank() > len(span):
            span.append(v)
            complement.append(c)
    assert len(complement) == 10
    columns = []
    for i in range(2):
        for c in complement:
            delta = np.zeros_like(full)
            delta[i*8:(i+1)*8] = multiply(c)
            columns.append((left @ delta @ right % PRIME).flatten())
    normal = np.array(columns, dtype=np.int64).T
    assert matrix(normal).rank() == 13
    return {'multiplication_space_dimension': 12, 'pencil_rank': 6,
            'normal_rank': 13, 'normal_minor': minor_certificate(normal, 13)}


def marked_curve_checks(t):
    u = sp.symbols('u:3')
    polynomial = sp.Poly(sp.Matrix(4, 4, lambda b, c:
        sum(int(t[a+1, b, c])*u[a] for a in range(3))).det(method='domain-ge'),
        *u, modulus=PRIME)
    def exponents(n):
        return [tuple(z.count(i) for i in range(3))
                for z in combinations_with_replacement(range(3), n)]
    index = {z: i for i, z in enumerate(exponents(7))}
    rows = []
    for variable in u:
        for h in exponents(4):
            row = [0]*len(index)
            for a, value in polynomial.diff(variable).terms():
                row[index[tuple(x+y for x, y in zip(a, h))]] = int(value)
            rows.append(row)
    assert matrix(rows).rank() == 36
    y = sp.symbols('y:2')
    restricted = sp.Matrix(4, 4, lambda a, c:
        sum(int(t[a, b+2, c])*y[b] for b in range(2))).det(method='domain-ge')
    assert not sp.Poly(restricted, *y, modulus=PRIME).is_zero
    return {'marked_plane_quartic_jacobian_rank': 36, 'residual_h_pencil_finite': True}


def rank_five_certificate(kernel):
    x = sp.symbols('x0:4')
    entries = [str(sum(int(kernel[a*6+i, j])*x[a] for a in range(4)))
               for i in range(6) for j in range(8)]
    script = f'''ring r={PRIME},(x0,x1,x2,x3),dp;
    matrix m[6][8]={','.join(entries)};
    ideal I=minor(m,6);
    ideal G=std(I);
    print("DIM");dim(G);print("DEG");degree(G);
    print("INFINITY");dim(std(I+ideal(x0)));
    print("AFFINE");vdim(std(I+ideal(x0-1)));
    ring s={PRIME},(x1,x2,x3),lp;
    map f=r,1,x1,x2,x3;
    option(redSB);
    ideal J=std(f(I));
    print("SHAPE");size(J);lead(J[1]);lead(J[2]);lead(J[3]);
    print("SQUAREFREE");gcd(J[1],diff(J[1],x3));
    exit;
    '''
    with TemporaryDirectory(prefix='nc-p3-k3-boundary-') as directory:
        path = Path(directory)/'certificate.sing'
        path.write_text(script)
        result = subprocess.run(['Singular', '-q', str(path)], text=True,
                                capture_output=True, check=True)
    output = result.stdout
    assert not re.search(r'^\s*\?', output, re.M), output+result.stderr
    for pattern in [r'DIM\s+1\b', r'degree \(proj\.\)\s*=\s*56\b',
                    r'INFINITY\s+0\b', r'AFFINE\s+56\b',
                    r'SHAPE\s+3\s+x3\^56\s+x2\s+x1\b', r'SQUAREFREE\s+1\b']:
        assert re.search(pattern, output), output
    return {'projective_dimension': 0, 'length': 56, 'points_at_x0_zero': False,
            'lex_leading_monomials': ['x3^56', 'x2', 'x1'],
            'univariate_derivative_gcd': 1, 'geometrically_reduced': True}


def main():
    w, _, _ = rational_example()
    data = np.array([int(x.p)*pow(int(x.q), -1, PRIME) % PRIME for x in w],
                    dtype=np.int64).reshape((4,)*4)
    t = np.tensordot(np.array([1, 2, 3, 5]), data, axes=1) % PRIME
    smooth = [smooth_quartic(np.moveaxis(t, axis, 0)) for axis in range(3)]
    assert smooth == [220]*3
    kernel, quotient = koszul_cohomology(t)
    print(json.dumps({'field': f'F_{PRIME}', 'input': 'rational_example, contraction(1,2,3,5)',
        'smooth_quartic_jacobian_ranks': smooth, 'koszul_ranks': [16, 16],
        'boundary_normal': boundary_normal(t, kernel, quotient),
        'marked_curve': marked_curve_checks(t),
        'rank_five_hyperplanes': rank_five_certificate(kernel),
        'scope': 'One exact good-reduction certificate plus the manuscript spreading argument. '
                 'No all-slice classification, AS test or irreducibility of the residual image.',
        'result': 'PASS'}, indent=2))


if __name__ == '__main__':
    main()
