#!/usr/bin/env python3
"""Positive image certificates from external six-row AS4 presentations.

No external table or source tensor is retained. Default field Q(i,sqrt(2));
optional cyclotomic_order/root_symbol selects Q(zeta_n). Reconstruct the
entire top intersection from480 equations. mode=split checks an invertible
(1,4,1) two-plane splitting, both alternating cuts, and the simple Bell
spectrum. mode=quantum_limit checks a nonnegative diagonal degeneration,
all24 quantum coefficients, triangle values and an optional modular tangent
upper bound. mode=support_twist checks a diagonal character from supplied
nonzero cyclic words and integer exponents, uniformly in their coefficients.
AS regularity of the supplied source is an external input.
"""
import argparse
import json
from functools import cache
from itertools import product, combinations
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM

WORDS = list(product(range(4), repeat=4))
INDEX = {q: j for j, q in enumerate(WORDS)}


def certificate(data):
    if data['mode'] == 'support_twist':
        support = data['support']
        assert support and all(len(q) == 4 and set(q) <= set('abcd') for q in support)
        weights = data['twist_exponents']
        assert len(weights) == 4 and all(isinstance(n,int) for n in weights)
        order=data.get('cyclotomic_order',16)
        source=data.get('nakayama_exponents',[2,6,10,14])
        character=data.get('top_character_exponent',2)
        assert isinstance(order,int) and order>0 and order%2==0
        assert len(source)==4 and all(isinstance(n,int)for n in source)
        assert isinstance(character,int)
        characters = {sum(weights['abcd'.index(c)] for c in q) % order for q in support}
        assert characters == {character%order}
        output = [(n+4*h-character) % order for n,h in zip(source,weights)]
        assert output == data['expected_nakayama_exponents']
        assert all(n in (0,order//2) for n in output)
        return {'field': 'Q(zeta%s)'%order, 'support_size': len(support),
                'top_character_exponent':character%order, 'twist_exponents': weights,
                'new_nakayama_exponents': output,
                'all_nonzero_coefficients_and_cyclotomic_conjugates': True}
    root = None
    if 'cyclotomic_order' in data:
        x = sp.Symbol('_root_variable')
        root = sp.CRootOf(sp.cyclotomic_poly(data['cyclotomic_order'], x), 0)
        K = sp.QQ.algebraic_field(root)
        root_symbol=sp.Symbol(data['root_symbol'])
        names = {data['root_symbol']: root_symbol}
    else:
        K = sp.QQ.algebraic_field(sp.I, sp.sqrt(2))
        names = {}
    @cache
    def parse(v):
        expr = sp.sympify(v, locals=names)
        assert not expr.has(sp.Float)
        if root is not None:
            numerator,denominator=sp.fraction(sp.cancel(expr))
            def evaluate(part):
                answer=K.zero
                for c in sp.Poly(part,root_symbol,domain=sp.QQ).all_coeffs():
                    answer=answer*K.unit+K.convert(c)
                return answer
            return evaluate(numerator)/evaluate(denominator)
        return K.from_sympy(expr)
    def matrix(rows):
        return DM(rows, (len(rows), len(rows[0])), K).to_sparse()
    R = matrix([[parse(v) for v in row] for row in data['relations']])
    assert R.shape == (6, 16) and R.rank() == 6
    ann = R.nullspace().transpose().to_list()
    equations = []
    for pos in range(3):
        rest = [j for j in range(4) if j not in (pos, pos+1)]
        for outside in product(range(4), repeat=2):
            for j in range(10):
                equations.append([ann[4*q[pos]+q[pos+1]][j]
                    if tuple(q[k] for k in rest) == outside else K.zero
                    for q in WORDS])
    E = matrix(equations)
    top = E.nullspace().transpose()
    assert top.shape == (256, 1)
    W = [row[0] for row in top.to_list()]
    scale = next(v for v in W if v)
    W = [v/scale for v in W]
    assert (E*matrix([[v] for v in W])).is_zero_matrix
    def flatten(tensor, order):
        values = [tensor[INDEX[tuple(q[order.index(j)] for j in range(4))]]
                  for q in WORDS]
        return matrix([values[j:j+16] for j in range(0, 256, 16)])
    assert all(flatten(W, (j, (j+1)%4, (j+2)%4, (j+3)%4)).rank() == 6
               for j in range(4))
    result = {'field': str(K), 'top_intersection_dimension': 1,
              'all_four_adjacent_ranks': [6]*4}
    if data['mode'] == 'split':
        permutations = data['permutations']
        assert len(permutations) == 4
        assert all(sorted(p) == list(range(4)) for p in permutations)
        moved = [K.zero]*256
        for q, v in zip(WORDS, W):
            moved[INDEX[tuple(permutations[j][q[j]] for j in range(4))]] = v
        assert all(sum(a >= 2 for a in q) == 2 for q, v in zip(WORDS, moved) if v)
        for pos in range(4):
            cut = flatten(moved, tuple((pos+j)%4 for j in range(4)))
            profiles = []
            for degree in range(3):
                cols = [4*a+b for a,b in product(range(4), repeat=2)
                        if int(a >= 2)+int(b >= 2) == degree]
                part = cut.extract(range(16), cols)
                profiles.append(part.rank())
                if degree != 1:
                    row = next(row for row in part.to_list() if any(row))
                    det = matrix([row[:2], row[2:]]).det()
                    assert det
            assert profiles == [1,4,1]
        bits = list(product(range(2), repeat=4))
        P = {q: moved[INDEX[tuple(q[j]+2*(j%2) for j in range(4))]] for q in bits}
        cuts = []
        for pos in [0,1]:
            values = [P[q[-pos:]+q[:-pos] if pos else q] for q in bits]
            cuts.append(matrix([values[j:j+4] for j in range(0,16,4)]))
        assert all(M.det() for M in cuts)
        eps = [[0,1],[-1,0]]
        J = matrix([[K(eps[a][c]*eps[b][d]) for c,d in product(range(2),repeat=2)]
                    for a,b in product(range(2),repeat=2)])
        S = J*cuts[0].transpose()*J*cuts[0]
        coefficients = S.charpoly()
        # The canonical source normalization gives this simple spectrum.
        assert coefficients == list(map(K, [1,0,-12,0,4]))
        z = sp.Symbol('z')
        polynomial = z**4-12*z**2+4
        assert sp.gcd(polynomial, sp.diff(polynomial,z)) == 1
        result.update(mode='split', all_color_profiles=[1,4,1],
            all_eight_pure_forms_invertible=True, both_alternating_cuts_invertible=True,
            adjoint_characteristic_polynomial=str(polynomial),
            simple_nonzero_spectrum=True, trace_zero=True)
    elif data['mode'] == 'quantum_limit':
        weights = data['weights']
        assert len(weights) == 4 and all(isinstance(n,int) for n in weights)
        degrees = [sum(weights[j] for j in q) for q in WORDS]
        minimum = min(n for n,v in zip(degrees,W) if v)
        support = [q for q,v,n in zip(WORDS,W,degrees) if v and n == minimum]
        assert len(support) == 24 and all(len(set(q)) == 4 for q in support)
        limit = [v if n == minimum else K.zero for v,n in zip(W,degrees)]
        ratios = {}
        for i,j in combinations(range(4),2):
            k,l = [k for k in range(4) if k not in (i,j)]
            ratios[i,j] = -limit[INDEX[j,i,k,l]]/limit[INDEX[i,j,k,l]]
        # Verify the whole quantum row space, not just six chosen ratios.
        quantum = []
        for (i,j), value in ratios.items():
            row = [K.zero]*16;row[4*i+j]=K.one;row[4*j+i]=-value
            quantum.append(row)
        Q = matrix(quantum);M = flatten(limit,(0,1,2,3))
        assert M.rank() == 6 and Q.vstack(M).rank() == 6
        faces = [ratios[i,j]*ratios[j,k]/ratios[i,k] for i,j,k in combinations(range(4),3)]
        assert faces[0]**2 == -K.one
        assert faces == [faces[0],-faces[0],faces[0],-faces[0]]
        result.update(mode='quantum_limit', integer_weights=weights,
            nonnegative_tensor_weight_differences=sorted({n-minimum for n,v in zip(degrees,W) if v}),
            complete_quantum_limit=True, triangle_pattern='(i,-i,i,-i), i^2=-1')
        if 'prime' in data:
            from flint import nmod_mat
            p = data['prime'];a = data['root_residue']
            assert root is not None and sp.isprime(p)
            assert int(sp.cyclotomic_poly(data['cyclotomic_order'],sp.Symbol('x')).subs('x',a)) % p == 0
            def residue(v):
                value = sp.Rational(K.to_sympy(v).subs(root,a))
                return int(value.p)*pow(int(value.q),-1,p)%p
            w = list(map(residue,W));linear=[]
            for order in [(0,1,2,3),(1,2,3,0)]:
                F=nmod_mat(16,16,[w[INDEX[tuple(q[order.index(j)]for j in range(4))]]for q in WORDS],p)
                assert F.rank()==6
                left,l=F.transpose().nullspace();right,r=F.nullspace();assert l==r==10
                linear.extend([[int(left[4*q[order[0]]+q[order[1]],j]*right[4*q[order[2]]+q[order[3]],k])for q in WORDS]for j,k in product(range(10),repeat=2)])
            L=nmod_mat(linear,p)
            assert L.rank()==180
            result.update(prime=p, full_schur_differential_rank=180,
                          projective_tangent_dimension_upper_bound=75)
    else:
        raise ValueError('Unknown mode')
    result['scope']='Exact positive comparison/degeneration; source AS and target component theorems are separate structural inputs.'
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(json.loads(Path(args.input).read_text()))},indent=2))
