#!/usr/bin/env python3
"""Positive image certificates from external six-row AS4 presentations.

No external table or source tensor is retained. Default field Q(i,sqrt(2));
optional cyclotomic_order/root_symbol selects Q(zeta_n). Reconstruct the
entire top intersection from480 equations. mode=split checks an invertible
(1,4,1) two-plane splitting, both alternating cuts, and the simple Bell
spectrum. mode=quantum_limit checks a nonnegative diagonal degeneration,
all24 quantum coefficients, triangle values and an optional modular tangent
upper bound. Add edge_flags=true to check the two flags of the isolated
PBW input and its edge Lie rank. mode=support_twist checks a diagonal character from supplied
nonzero cyclic words and integer exponents, uniformly in their coefficients.
mode=recovered_support_twist first recovers the entire highest line from
the supplied six relations and verifies its twisted rotation. Optional
prime/root_residue gives a checked reduction and linear tangent bounds.
Set finite_points=true to check all four projective point-support strata
on that same reduction as well; no all-degree AS assertion follows.
mode=half_period_orthogonal_frame compares the recovered top, after four
supplied invertible slot_bases, with the public q=I half-period frame and
four supplied nonzero weights summing to one. Its volume and wedge signs
are fixed as H=epsilon,c=-1. This is a coefficient comparison, not AS recognition.
mode=walsh14_anchor checks four supplied invertible bases against the public
rank-fourteen Walsh representative R=1,Q=sqrt(2),N=0, including all256
coefficients. Optional prime certifies the rational source tangent bound.
mode=rank_six_family checks a cyclic rational tensor family on a declared
localization: all coefficients are regular, a specified six-minor is a unit,
and every Schur remainder vanishes. Its supplied point is checked by the
walsh14_anchor certificate. No AS assertion is made for intermediate fibers.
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


def check_edge_flags(R, K):
    """Two flags, the mixed graph and the Lie algebra over Q(zeta_16)."""
    rows = R.rref()[0].to_list()
    v = sp.Symbol('v')
    def polynomial(a):
        return sum(sp.Rational(c)*v**i for i, c in enumerate(reversed(a.to_list())))
    poly = sp.Matrix([[polynomial(a) for a in row] for row in rows])
    x = sp.symbols('x0:4')
    M = sp.Matrix.vstack(*(sp.Matrix(1, 4, x)*sp.Matrix(4, 4, row)
                            for row in poly.tolist()))
    for j in (0, 1):
        N = M.subs({x[i]: int(i == j) for i in range(j+1)})
        minors = [N[list(I), :].det(method='domain-ge')
                  for I in combinations(range(6), 4)]
        basis = sp.groebner(minors + [v**8+1], *x[j+1:], v,
                            order='grevlex', domain=sp.QQ)
        assert basis.contains(sp.S.One)
    # A single line on the left suffices: every slot is a first slot.
    assert all(sp.rem(sp.expand(m), v**8+1, v) == 0 for m in
               (M[list(I), :].det(method='domain-ge').subs({x[0]: 0, x[1]: 0})
                for I in combinations(range(6), 4)))

    def mat(a):
        return DM(a, (len(a), len(a[0])), K)
    # Project the kernel of V tensor V onto the mixed summands.
    vv = [10, 11, 14, 15]
    uv = [2, 3, 6, 7]
    vu = [8, 12, 9, 13]
    mixed = R.extract(range(6), vv).transpose().nullspace()*R
    graph, pivots = mixed.extract(range(mixed.shape[0]), uv+vu).rref()
    assert pivots == (0, 1, 2, 3)
    G = graph.extract(range(4), range(4, 8)).to_list()
    assert {(i, j) for i, j in product(range(4), repeat=2) if G[i][j]} == {
        (0, 0), (1, 1), (2, 2), (3, 3), (2, 1)}
    assert G[0][0]*G[3][3] != G[1][1]*G[2][2]

    annihilator = R.nullspace().to_list()
    lie = [[sum((r[4*i+j]*h[4*l+j] if side == 0 else r[4*j+i]*h[4*j+l])
                for j in range(4)) for side, l, i in product(range(2), range(4), range(4))]
           for r in rows for h in annihilator]
    assert mat(lie).rank() == 30
    # RREF row weights for the diagonal comparison.
    supports = [{i for i, a in enumerate(row) if a} for row in rows]
    for support in ({0, 7, 13}, {2, 5, 8}, {3, 12}, {6, 9, 12}):
        assert support in supports
    assert all(len({(i//4+i%4) % 4 for i in support}) == 1 for support in supports)
    return dict(left_point_support='coordinate line', mixed_graph_rank=4,
                mixed_product_divisor_degrees=[[1, 0], [0, 1], [1, 1]],
                edge_lie_rank=30, diagonal_weights_checked=True)


def certificate(data):
    if data['mode'] == 'rank_six_family':
        parameters = tuple(sp.Symbol(v) for v in data['parameters'])
        assert parameters
        names = {str(v):v for v in parameters}
        field = sp.QQ_I.frac_field(*parameters)
        def expr(value):
            v = sp.sympify(value,locals=names)
            assert not v.has(sp.Float) and v.free_symbols <= set(parameters)
            return sp.cancel(v)
        units = [sp.Poly(expr(v),*parameters,domain=sp.QQ_I)
                 for v in data['unit_polynomials']]
        assert units and all(not v.is_zero for v in units)
        def is_unit_polynomial(v):
            p = sp.Poly(v,*parameters,domain=sp.QQ_I)
            assert not p.is_zero
            for unit in units:
                while True:
                    common = p.gcd(unit)
                    if common.total_degree() == 0:
                        break
                    p = p.exquo(common)
            return p.total_degree() == 0
        w = [expr(v) for v in data['tensor']]
        assert len(w) == 256
        assert all(is_unit_polynomial(sp.denom(v)) for v in w)
        assert all(w[INDEX[q]] == w[INDEX[q[1:]+q[:1]]] for q in WORDS)
        cut = DM.from_Matrix(sp.Matrix(16,16,w)).convert_to(field)
        rows,columns = data['minor_rows'],data['minor_columns']
        assert len(rows) == len(columns) == len(set(rows)) == len(set(columns)) == 6
        assert all(j in range(16) for j in rows+columns)
        pivot = cut.extract(rows,columns)
        det = field.to_sympy(pivot.det())
        assert all(is_unit_polynomial(v) for v in sp.fraction(sp.cancel(det)))
        assert (cut-cut.extract(range(16),columns)*pivot.inv()
                *cut.extract(rows,range(16))).is_zero_matrix
        point = {p:sp.sympify(data['point'][str(p)]) for p in parameters}
        assert all(not v.free_symbols and not v.has(sp.Float) for v in point.values())
        assert all(unit.as_expr().subs(point) != 0 for unit in units)
        special = sp.Matrix(16,16,w).subs(point)
        anchor = certificate({'mode':'walsh14_anchor',
            'relations':[[str(v) for v in row] for row in special[rows,:].tolist()],
            'bases':data['bases'],'prime':data['prime']})
        return {'mode':'rank_six_family','field':str(field),
            'regular_on_declared_localization':True,'six_minor_is_unit':True,
            'all_schur_remainders_zero':True,'all_four_adjacent_ranks':[6]*4,
            'special_anchor':anchor,
            'scope':'Actual irreducible rank-six tensor family through the certified Walsh anchor. Intermediate AS regularity is not asserted.'}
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
    if data['mode'] == 'recovered_support_twist':
        assert root is not None
        order = data['cyclotomic_order']
        source = data['nakayama_exponents']
        assert len(source) == 4 and all(isinstance(n, int) for n in source)
        assert all(W[INDEX[q[-1:]+q[:-1]]] == -K.unit**source[q[-1]]*v
                   for q, v in zip(WORDS, W))
        support = [''.join('abcd'[j] for j in q)
                   for q, v in zip(WORDS, W) if v]
        result['recovered_character'] = certificate({**data,
            'mode': 'support_twist', 'support': support})
        result['all_256_twisted_rotation_identities'] = True
        if 'prime' in data:
            from verify_external_finite_window import linear_certificate, certificate as finite_certificate
            p, residue = data['prime'], data['root_residue']
            assert sp.isprime(p) and p > 3 and isinstance(residue, int)
            assert int(sp.cyclotomic_poly(order, x).subs(x, residue)) % p == 0
            reduced = []
            for value in W:
                v = 0
                for coefficient in value.to_list():
                    rational = sp.Rational(coefficient)
                    v = (v*residue + int(rational.p)*pow(int(rational.q), -1, p)) % p
                reduced.append(v)
            check = finite_certificate if data.get('finite_points', False) else linear_certificate
            result['checked_reduction_linear_certificate'] = check(
                {'prime': p, 'tensor': reduced})
    elif data['mode'] == 'half_period_orthogonal_frame':
        weights = [parse(v) for v in data['weights']]
        assert len(weights) == 4 and all(weights) and sum(weights, K.zero) == K.one
        bases = [matrix([[parse(v) for v in row] for row in rows])
                 for rows in data['slot_bases']]
        assert len(bases) == 4 and all(B.shape == (4, 4) and B.det() for B in bases)
        moved = W[:]
        for slot, B in enumerate(bases):
            rows = B.to_list()
            out = [K.zero]*256
            for q, value in zip(WORDS, moved):
                for a in range(4):
                    out[INDEX[q[:slot]+(a,)+q[slot+1:]]] += rows[a][q[slot]]*value
            moved = out
        half = K.one/K.convert(2)
        target = []
        for a, b, c, d in WORDS:
            value = -half/weights[a] if a == b == c == d else K.zero
            value += half*K.convert(int(a == b and c == d))
            value += half*K.convert(int(sp.LeviCivita(a, b, c, d)))
            value -= half*K.convert(int(a == c and b == d)-int(a == d and b == c))
            target.append(value)
        pivot = next(j for j, v in enumerate(target) if v)
        scalar = moved[pivot]/target[pivot]
        assert scalar and all(a == scalar*b for a, b in zip(moved, target))
        assert all(flatten(target, (j, (j+1) % 4, (j+2) % 4, (j+3) % 4)).rank() == 6
                   for j in range(4))
        result.update(mode='half_period_orthogonal_frame',
            four_invertible_bases=True, all_256_coefficients_match=True,
            frame_q='identity4', weights=data['weights'],
            multiplier=str(K.to_sympy(scalar)))
    elif data['mode'] == 'walsh14_anchor':
        from verify_walsh_rank_fourteen_orbits import framed_tensor
        bases = [matrix([[parse(v) for v in row] for row in rows])
                 for rows in data['bases']]
        assert len(bases) == 4 and all(B.shape == (4,4) and B.det() for B in bases)
        moved = W[:]
        for slot, B in enumerate(bases):
            rows = B.to_list(); out = [K.zero]*256
            for q, value in zip(WORDS,moved):
                if value:
                    for a in range(4):
                        out[INDEX[q[:slot]+(a,)+q[slot+1:]]] += rows[a][q[slot]]*value
            moved = out
        target = [K.zero]*256
        atoms = [K.one,K.one,parse('sqrt(2)'),K.zero]
        for q,(exponent,atom) in framed_tensor(False).items():
            target[INDEX[q]] = parse('I')**exponent*atoms[atom]
        first = next(j for j,v in enumerate(target) if v)
        multiplier = moved[first]/target[first]
        assert multiplier and all(a == multiplier*b for a,b in zip(moved,target))
        assert flatten(target,(0,2,1,3)).rank() == 14
        result.update(mode='walsh14_anchor', four_invertible_bases=True,
            all_256_coefficients_match=True, walsh_coordinate_z=0,
            target_opposite_rank=14)
        if 'prime' in data:
            from verify_external_finite_window import linear_certificate
            p = data['prime']; values = []
            for value in W:
                a = sp.Rational(K.to_sympy(value))
                values.append(int(a.p)*pow(int(a.q),-1,p)%p)
            bound = linear_certificate({'prime':p,'tensor':values})
            assert bound['affine_tangent_dimension_upper_bound'] == 76
            result['rational_source_linear_certificate'] = bound
    elif data['mode'] == 'split':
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
        if data.get('edge_flags'):
            assert data['cyclotomic_order'] == 16
            result.update(check_edge_flags(R, K))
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
