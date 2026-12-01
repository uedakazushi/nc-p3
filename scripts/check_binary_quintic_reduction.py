#!/usr/bin/env python3
"""Exact quintic H2 reduction for the binary finite-point fixture.

Reconstructs the point algebra without Groebner bases, reuses the canonical
word quotients, and verifies chain/evaluation identities over Q or Z.
Good-prime minors certify the remaining Q ranks using the proved upper
bounds. All selected pivots are units at the same prime, so the displayed
Theta reduction is the reduction of an actual rational choice of bases.
No finite-field deficiency is used as an upper bound. No all-degree claim.

The optional --rational also expands rational quotient bases and directly
checks the two 60-by-24 matrices. It is substantially slower and is not
needed for the good-prime proof. python-flint and NumPy are required.
No cache is written unless --point-cache is explicitly supplied.
"""
import argparse
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
import pickle
import sys
import time

import sympy as sp
import numpy as np
from flint import fmpz_mat, nmod_mat

def qrref(matrix):
    reduced,pivots = sp.polys.matrices.DomainMatrix.from_Matrix(matrix).to_field().to_dense().rref()
    return reduced.to_Matrix(),pivots


def qrank(matrix):
    return len(qrref(matrix)[1])


def qmul(*matrices):
    result = sp.polys.matrices.DomainMatrix.from_Matrix(matrices[0]).to_field().to_dense()
    for matrix in matrices[1:]:
        result = result.matmul(sp.polys.matrices.DomainMatrix.from_Matrix(matrix).to_field().to_dense())
    return result.to_Matrix()


def clear_rows(matrix):
    rows,scales = [],[]
    for i in range(matrix.rows):
        scale = lcm(*(int(v.q) for v in matrix.row(i)))
        row = [int(v*scale) for v in matrix.row(i)]
        divisor = gcd(*row)
        if divisor:
            row = [v//divisor for v in row]
            scale = sp.Rational(scale,divisor)
        rows.append(row)
        scales.append(scale)
    return fmpz_mat(rows),scales


def exact_product_equal(first,second,expected):
    left,rs = clear_rows(first)
    right_t,cs = clear_rows(second.T)
    product_matrix = left*right_t.transpose()
    assert all(product_matrix[i,j] == expected[i,j]*rs[i]*cs[j]
               for i in range(expected.rows) for j in range(expected.cols))


def mod_matrix(matrix,prime):
    # Failure here means that the chosen prime is not a permitted reduction.
    return np.array([int(v.p)%prime * pow(int(v.q)%prime,-1,prime)%prime
                     for v in matrix],dtype=np.int64).reshape(matrix.shape)


def mod_rref(matrix,prime):
    echelon,rank = nmod_mat(matrix.tolist(),prime).rref()
    array = np.array(echelon.tolist(),dtype=np.int64)
    pivots = [int(np.flatnonzero(array[i])[0]) for i in range(rank)]
    return array,pivots


def mod_nullspace(matrix,prime):
    reduced,pivots = mod_rref(matrix,prime)
    free = [j for j in range(matrix.shape[1]) if j not in pivots]
    result = np.zeros((matrix.shape[1],len(free)),dtype=np.int64)
    result[free,range(len(free))] = 1
    result[np.ix_(pivots,range(len(free)))] = -reduced[np.ix_(range(len(pivots)),free)]%prime
    assert not np.any(matrix@result%prime)
    return result


def mod_left_inverse(matrix,prime):
    rows = mod_rref(matrix.T,prime)[1]
    assert len(rows) == matrix.shape[1]
    inverse = np.array(nmod_mat(matrix[rows,:].tolist(),prime).inv().tolist(),dtype=np.int64)
    result = np.zeros((matrix.shape[1],matrix.shape[0]),dtype=np.int64)
    result[:,rows] = inverse
    assert np.array_equal(result@matrix%prime,np.eye(matrix.shape[1],dtype=np.int64))
    return result


def qnullspace(matrix):
    reduced,pivots = qrref(matrix)
    free = [i for i in range(matrix.cols) if i not in pivots]
    result = sp.zeros(matrix.cols,len(free))
    for j,column in enumerate(free):
        result[column,j] = 1
        for row,pivot in enumerate(pivots):
            result[pivot,j] = -reduced[row,column]
    assert qmul(matrix,result) == sp.zeros(matrix.rows,result.cols)
    return result


def left_inverse(matrix):
    rows = list(qrref(matrix.T)[1])
    assert len(rows) == matrix.cols
    selector = sp.eye(matrix.rows)[rows,:]
    result = qmul(matrix[rows,:].inv(method='DM'), selector)
    assert qmul(result,matrix) == sp.eye(matrix.cols)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--point-cache',type=Path)
    parser.add_argument('--rational',action='store_true')
    args = parser.parse_args()
    sys.path[:0] = [str(args.repo / 'scripts'), str(args.repo / 'computations')]
    from general_cut_tor import word_frame
    from verify_quartic_obstruction import relation_matrix
    from binary_point_algebra import build
    started = time.monotonic()
    if args.point_cache is not None and args.point_cache.exists():
        with args.point_cache.open('rb') as stream:
            data = pickle.load(stream)
    else:
        data = build(args.repo,args.point_cache)
    windows, tensor = data['windows'], data['tensor']
    regular, coordinates = data['regular'], data['coordinates']

    def mult(vector):
        return sum((c*m for c,m in zip(vector,regular) if c),sp.zeros(20))

    coordinate_matrices = [[mult(points[:,a]) for a in range(4)] for points in coordinates]
    unit = sp.eye(20)[:,0]

    @lru_cache(None)
    def frame(start,length):
        basis,words = word_frame(windows,start%4,length)
        quotient = sp.Matrix(len(basis),4**length,lambda i,j:basis[i].get(j,0))
        assert quotient[:,words] == sp.eye(len(words))
        return quotient,words

    @lru_cache(None)
    def evaluation(start,length):
        raw = unit
        for step in range(length):
            # Lex order: append the new coordinate as the last letter.
            raw = sp.Matrix.hstack(*(coordinate_matrices[(start+step)%4][a]*raw[:,j]
                                     for j in range(raw.cols) for a in range(4)))
        quotient,words = frame(start,length)
        result = raw[:,words]
        exact_product_equal(result,quotient,raw)
        return result

    for i in range(4):
        q2,w2 = frame((i+3)%4,2)
        q3,w3 = frame((i+2)%4,3)
        q4,w4 = frame((i+1)%4,4)
        assert (q2.rows,q3.rows,q4.rows) == (10,20,35)
        e3 = evaluation((i+2)%4,3)
        e4 = evaluation((i+1)%4,4)
        prime = 1009
        e3_mod,e4_mod = mod_matrix(e3,prime),mod_matrix(e4,prime)
        triple_rank = len(mod_rref(e3_mod,prime)[1])
        assert triple_rank == (16 if i%2 == 0 else 20)
        assert len(mod_rref(e4_mod,prime)[1]) == 20
        print(f'Q: start{i}, triple evaluation rank{triple_rank}, A4 dimension35',flush=True)

        r = relation_matrix(windows[i])
        d2 = sp.zeros(4*35,6*20)
        for relation,basis in product(range(6),range(20)):
            for a,b in product(range(4),repeat=2):
                if r[4*a+b,relation]:
                    d2[35*a:35*(a+1),20*relation+basis] += \
                        r[4*a+b,relation]*q4[:,64*b+w3[basis]]

        # The cubic basis is the top tensor contracted at its fourth factor.
        def rotated_word(a,b,c,d):
            digits = [0]*4
            for k,letter in enumerate((a,b,c,d)):
                digits[(i+k)%4] = letter
            return sum(letter*4**(3-k) for k,letter in enumerate(digits))
        cubic = sp.Matrix(64,4,lambda row,col:
                          tensor.get(rotated_word(row//16,(row//4)%4,row%4,col),0))
        inclusion = sp.kronecker_product(r,sp.eye(4))
        coeff = qmul(left_inverse(inclusion),cubic)
        assert qmul(inclusion,coeff) == cubic
        d3 = sp.zeros(120,40)
        for syzygy,basis in product(range(4),range(10)):
            for relation,c in product(range(6),range(4)):
                value = coeff[4*relation+c,syzygy]
                if value:
                    d3[20*relation:20*(relation+1),10*syzygy+basis] += \
                        value*q3[:,16*c+w2[basis]]
        print(f'Q: start{i}, d2 and d3 constructed',flush=True)
        exact_product_equal(d2,d3,sp.zeros(140,40))
        d2_mod,d3_mod = mod_matrix(d2,prime),mod_matrix(d3,prime)
        d3_pivots = mod_rref(d3_mod,prime)[1]
        assert len(d3_pivots) == 36
        epsilon = 0
        if i%2 == 0:
            next_relations = relation_matrix(windows[(i+2)%4])
            wedge = list(combinations(range(4),2))
            alternation = sp.Matrix(24,24,lambda row,col:
                (next_relations[4*(row//6)+wedge[row%6][0],col//4]
                 if col%4 == wedge[row%6][1] else 0)
                - (next_relations[4*(row//6)+wedge[row%6][1],col//4]
                   if col%4 == wedge[row%6][0] else 0))
            epsilon = 24-qrank(alternation)
            assert epsilon == (0 if i == 0 else 2)
            assert len(mod_rref(mod_matrix(alternation,prime),prime)[1]) == 24-epsilon
        evaluated = np.kron(np.eye(4,dtype=np.int64),e4_mod)@d2_mod%prime
        assert len(mod_rref(evaluated,prime)[1]) == 60-epsilon
        z = mod_nullspace(evaluated,prime)
        boundaries = d3_mod[:,d3_pivots]
        pivots = mod_rref(np.concatenate((boundaries,z),axis=1),prime)[1]
        complement = [column-36 for column in pivots if column >= 36]
        source_dimension = 24+epsilon
        assert len(complement) == source_dimension
        representatives = z[:,complement]
        assert len(mod_rref(np.concatenate((boundaries,representatives),axis=1),prime)[1]) == 60+epsilon
        kernel4 = mod_nullspace(e4_mod,prime)
        assert kernel4.shape == (35,15)
        target = np.kron(np.eye(4,dtype=np.int64),kernel4)
        image = d2_mod@representatives%prime
        theta = mod_left_inverse(target,prime)@image%prime
        assert theta.shape == (60,source_dimension)
        assert np.array_equal(target@theta%prime,image)
        theta_rows = mod_rref(theta.T,prime)[1]
        assert len(theta_rows) == source_dimension
        minor = int(nmod_mat(theta[theta_rows,:].tolist(),prime).det())
        assert minor
        print(f'Q-CERT start{i}: prime={prime}, S3={triple_rank}, S4=20, delta=0, '
              f'rank(d3)=36, rank(evaluated d2)={60-epsilon}, '
              f'Theta shape60x{source_dimension} rank{source_dimension}, '
              f'nonzero minor={minor}; quintic H2=0.',flush=True)
        if args.rational and i%2:
            evaluated_q = qmul(sp.kronecker_product(sp.eye(4),e4),d2)
            z_q = qnullspace(evaluated_q)
            boundaries_q = d3[:,d3_pivots]
            q_pivots = qrref(boundaries_q.row_join(z_q))[1]
            q_complement = [column-36 for column in q_pivots if column >= 36]
            assert len(q_complement) == 24
            representatives_q = z_q[:,q_complement]
            kernel4_q = qnullspace(e4)
            target_q = sp.kronecker_product(sp.eye(4),kernel4_q)
            image_q = qmul(d2,representatives_q)
            theta_q = qmul(left_inverse(target_q),image_q)
            exact_product_equal(target_q,theta_q,image_q)
            assert theta_q.shape == (60,24) and qrank(theta_q) == 24
            print(f'Q-DIRECT start{i}: expanded rational Theta60x24 has rank24.',flush=True)
    print(f'Elapsed {time.monotonic()-started:.2f}s',flush=True)


if __name__ == '__main__':
    main()
