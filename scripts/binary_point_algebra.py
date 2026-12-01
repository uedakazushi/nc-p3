#!/usr/bin/env python3
"""Reconstruct the exact 20-dimensional point algebra for the binary fixture.

2026-12-02 / v1. Reuses the canonical rational tensor.
No algebraic-number splitting and no Groebner basis are required.
"""
import argparse
from itertools import combinations, permutations, product
from pathlib import Path
import pickle
import sys
import time

import sympy as sp

def qrank(matrix):
    return len(sp.polys.matrices.DomainMatrix.from_Matrix(matrix).to_field().rref()[1])


def monomials(degree):
    return [e for e in product(range(degree+1), repeat=3) if sum(e) == degree]


def projected_minors(window,variables):
    x = (sp.Integer(1),) + variables
    relations = [sp.Matrix(4,4,lambda a,b:r.get((a,b),0)) for r in window]
    incidence = sp.Matrix(6,4,lambda i,b:sum(x[a]*relations[i][a,b] for a in range(4)))
    linear_polys = [[sp.Poly(incidence[i,j],*variables) for j in range(4)] for i in range(6)]
    polynomials = []
    for rows in combinations(range(6),4):
        determinant = sp.Poly(0,*variables)
        for permutation in permutations(range(4)):
            inversions = sum(permutation[a]>permutation[b] for a,b in combinations(range(4),2))
            term = sp.Poly((-1)**inversions,*variables)
            for j,row in enumerate(rows):
                term *= linear_polys[row][permutation[j]]
            determinant += term
        polynomials.append(determinant)
    return polynomials


def build(repo=None, cache_path=None):
    """Return exact data; the optional cache is scratch and easily regenerated."""
    repo = Path(repo) if repo is not None else Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(repo / 'scripts'), str(repo / 'computations')]
    from check_binary_serre_obstruction import binary_tensor
    from frobenius_tensor import reconstructed_windows, digits
    started = time.monotonic()
    tensor = binary_tensor()
    assert all(tensor.get(sum(d[j] * 4**(3-i) for i, j in enumerate((2,1,0,3))), 0) == value
               for word, value in tensor.items() for d in [digits(word)])
    windows = reconstructed_windows(tensor)
    for i in (0,2):
        forward = sp.Matrix(16,6,lambda row,col:windows[i][col].get(divmod(row,4),0))
        reverse = sp.Matrix(16,6,lambda row,col:windows[(i+1)%4][col].get((row%4,row//4),0))
        assert qrank(forward.row_join(reverse)) == 6
    print('Q: tensor and opposite 0,2 symmetry reconstructed', flush=True)
    variables = sp.symbols('x y z')
    polynomials = projected_minors(windows[0],variables)
    print('Q: fifteen quartic minors expanded',flush=True)
    low = sum((monomials(d) for d in range(4)), [])
    high = monomials(4)
    def coeff(p,e):
        return p.coeff_monomial(sp.prod(t**n for t,n in zip(variables,e)))
    leading = sp.Matrix([[coeff(p,e) for e in high] for p in polynomials])
    lower = sp.Matrix([[coeff(p,e) for e in low] for p in polynomials])
    assert qrank(leading) == 15
    reduction = -leading.inv(method='DM') * lower
    opposite_polynomials = projected_minors(windows[2],variables)
    opposite_leading = sp.Matrix([[coeff(p,e) for e in high] for p in opposite_polynomials])
    opposite_lower = sp.Matrix([[coeff(p,e) for e in low] for p in opposite_polynomials])
    assert qrank(opposite_leading) == 15
    assert opposite_leading*reduction+opposite_lower == sp.zeros(15,20)
    print('Q: both opposite edge projections have the same finite degree20 point ideal',flush=True)
    indices = {e:i for i,e in enumerate(low)}
    high_indices = {e:i for i,e in enumerate(high)}
    identity = sp.eye(20)
    multiplication = [identity]
    for j in range(3):
        columns = []
        for e in low:
            target = tuple(n + int(k == j) for k,n in enumerate(e))
            columns.append(identity[:,indices[target]] if target in indices
                           else reduction[high_indices[target],:].T)
        multiplication.append(sp.Matrix.hstack(*columns))
    assert all(a*b == b*a for a,b in combinations(multiplication[1:],2))
    regular = [sp.prod([multiplication[j+1]**e[j] for j in range(3)], start=identity)
               for e in low]
    unit = identity[:,0]
    assert all(m*unit == identity[:,i] for i,m in enumerate(regular))
    trace_vector = sp.Matrix([[sp.trace(m) for m in regular]])
    trace_pairing = sp.Matrix.vstack(*(trace_vector*m for m in regular))
    assert trace_pairing == trace_pairing.T
    assert qrank(trace_pairing) == 20
    print('Q: exact commutative reduced point algebra dimension20; affine leading minors rank15', flush=True)

    def mult(vector):
        result = sp.zeros(20)
        for coefficient,matrix in zip(vector,regular):
            if coefficient:
                result += coefficient*matrix
        return result

    coordinates0 = sp.Matrix.hstack(*(m*unit for m in multiplication))

    def next_coordinates(start, current):
        rs = [sp.Matrix(4,4,lambda a,b:r.get((a,b),0)) for r in windows[start]]
        current_mult = [mult(current[:,a]) for a in range(4)]
        blocks = [[sum((r[a,b]*current_mult[a] for a in range(4)), sp.zeros(20))
                   for b in range(4)] for r in rs]
        # Work on the chart that the last next coordinate is one.
        for selected in combinations(range(6),3):
            left = sp.Matrix.vstack(*(sp.Matrix.hstack(*blocks[j][:3]) for j in selected))
            if qrank(left) != 60:
                continue
            right = -sp.Matrix.vstack(*(blocks[j][3]*unit for j in selected))
            solution = left.inv(method='DM')*right
            result = sp.Matrix.hstack(*(solution[20*b:20*(b+1),:] for b in range(3)),unit)
            assert all(sum((blocks[j][b]*result[:,b] for b in range(4)), sp.zeros(20,1))
                       == sp.zeros(20,1) for j in range(6))
            print(f'Q: edge{start} next coordinates, invertible 3-by-3 D minor rows={selected}', flush=True)
            return result
        raise RuntimeError(f'No unit selected 3-minor on edge{start}; change affine chart')

    coordinates1 = next_coordinates(0,coordinates0)
    coordinates3 = next_coordinates(2,coordinates0)
    coordinates = [coordinates0,coordinates1,coordinates0,coordinates3]
    for start in range(4):
        current,following = coordinates[start],coordinates[(start+1)%4]
        current_mult = [mult(current[:,a]) for a in range(4)]
        for r in windows[start]:
            value = sum((sp.Rational(c)*current_mult[a]*following[:,b]
                         for (a,b),c in r.items()),sp.zeros(20,1))
            assert value == sp.zeros(20,1)
    print('Q: all four edge relations vanish in D', flush=True)
    output = {'tensor':tensor,'windows':windows,'regular':regular,'coordinates':coordinates,
              'basis_monomials':low}
    if cache_path is not None:
        with Path(cache_path).open('wb') as stream:
            pickle.dump(output,stream)
    print(f'Q: point algebra complete; elapsed {time.monotonic()-started:.2f}s',flush=True)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--repo',type=Path)
    parser.add_argument('--cache',type=Path)
    args = parser.parse_args()
    build(args.repo,args.cache)
