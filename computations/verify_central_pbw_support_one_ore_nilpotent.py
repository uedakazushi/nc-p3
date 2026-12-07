#!/usr/bin/env python3
"""Exact Ore relative Jacobians and a two-nilpotent tensor family, 2026-12-07.

Run from the repository root:
    python computations/verify_central_pbw_support_one_ore_nilpotent.py
    python computations/verify_central_pbw_support_one_ore_nilpotent.py --output /tmp/ore-nilpotent.json

Only the 28-word weights +/-2 and the 70-word weight-zero block are used.
The latter checks one mixed quadratic term, not a higher-order 19-variable
Schur expansion.  The theorem supplies the separate formal/Rees deduction.
Only SymPy and the existing rank-six tensor word/flattening helper are needed.
No previous JSON or scratch-only module is required. No file is written by default.
"""
import argparse
import json
from pathlib import Path
import sys
import sympy as sp
from sympy.polys.matrices import DomainMatrix

helper=Path(__file__).resolve().parent
if not (helper/'verify_central_pbw_rank_six_tangent.py').is_file():
    helper=helper/'nc-p3'/'computations'
sys.path.insert(0,str(helper))
import verify_central_pbw_rank_six_tangent as base


def cyclic(word):
    result=sp.zeros(256,1)
    for j in range(4):result[base.INDEX[word[j:]+word[:j]]]+=(-1)**j
    return result

def ore_tensor(a,b,s,h):
    return (-cyclic((0,1,2,3))+cyclic((0,1,3,2))/b
            +cyclic((0,2,1,3))/(a*b)-cyclic((0,2,3,1))/a
            -cyclic((0,3,1,2))+cyclic((0,3,2,1))/(a*b)
            +s*cyclic((0,0,0,3))/(a*b)-cyclic((0,3,3,3))/(a*b)
            -h*cyclic((0,3,0,3))/(2*a*b))

def matrix_factor(matrix):return matrix.applyfunc(sp.factor)

def cut_data(tensor,point,left,right,words,weight,details=False):
    matrix=base.flatten(tensor,left,right)
    special=matrix.subs(point)
    cols=list(special.rref()[1])
    rows=list(special[:,cols].T.rref()[1])
    assert len(rows)==len(cols)==6
    other_rows=[i for i in range(16) if i not in rows]
    other_cols=[i for i in range(16) if i not in cols]
    pivot=matrix.extract(rows,cols)
    inverse=matrix_factor(pivot.inv())
    determinant=sp.factor(pivot.det())
    c=matrix.extract(other_rows,cols)*inverse
    b=inverse*matrix.extract(rows,other_cols)
    assert matrix_factor(matrix.extract(other_rows,other_cols)
                         -matrix.extract(other_rows,cols)*b)==sp.zeros(10,10)
    u,v=sp.zeros(10,16),sp.zeros(16,10)
    for i,row in enumerate(other_rows):
        u[i,row]=1
        for j,pivot_row in enumerate(rows):u[i,pivot_row]=-c[i,j]
    for j,col in enumerate(other_cols):
        v[col,j]=1
        for i,pivot_col in enumerate(cols):v[pivot_col,j]=-b[i,j]
    letters=(0,1,-1,0)
    pair_weights=[letters[i//4]+letters[i%4] for i in range(16)]
    active=[(i,j) for i,row in enumerate(other_rows) for j,col in enumerate(other_cols)
            if pair_weights[row]+pair_weights[col]==weight]
    assert len(active)==(12 if abs(weight)==2 else 26)
    equations=sp.Matrix([[u[i,4*word[left[0]]+word[left[1]]]
                          *v[4*word[right[0]]+word[right[1]],j] for word in words]
                        for i,j in active])
    record={'left':list(left),'right':list(right),'pivot_rows':rows,'pivot_cols':cols,
            'pivot_determinant':str(determinant),'active_rows':active}
    if details:record.update({'u':u,'v':v,'inverse':inverse})
    return record,matrix_factor(equations)

def orbit_columns(tensor,words,weight):
    target,source=(1,2) if weight==2 else (2,1)
    index={word:i for i,word in enumerate(words)}
    result=sp.zeros(len(words),4)
    for factor in range(4):
        for word,value in zip(base.WORDS,tensor):
            if value and word[factor]==source:
                moved=list(word);moved[factor]=target
                result[index[tuple(moved)],factor]+=value
    return result

def exact_det(matrix):
    domain_matrix=DomainMatrix.from_Matrix(matrix)
    return sp.factor(domain_matrix.domain.to_sympy(domain_matrix.det()))

def positive_cycle(word):
    result=sp.zeros(256,1)
    for j in range(4):result[base.INDEX[word[j:]+word[:j]]]+=1
    return result

def kernel_direction(tensor,point,weight):
    words=[word for word in base.WORDS if sum((0,1,-1,0)[x] for x in word)==weight]
    blocks=[]
    for left,right in [((0,1),(2,3)),((1,2),(3,0))]:
        _,block=cut_data(tensor,point,left,right,words,weight)
        blocks.append(block)
    linear=blocks[0].col_join(blocks[1])
    orbit=orbit_columns(tensor,words,weight)
    orbit_rows=list(orbit.subs(point).T.rref()[1])
    normal_cols=[i for i in range(28) if i not in orbit_rows]
    normal=linear[:,normal_cols]
    reduced,pivots=DomainMatrix.from_Matrix(normal).to_field().rref()
    reduced=reduced.to_Matrix()
    assert len(pivots)==23
    free=next(i for i in range(24) if i not in pivots)
    values=sp.zeros(24,1);values[free]=1
    for row,col in enumerate(pivots):values[col]=-reduced[row,free]
    values=matrix_factor(values)
    assert matrix_factor(normal*values)==sp.zeros(24,1)
    direction=sp.zeros(256,1)
    for col,value in zip(normal_cols,values):direction[base.INDEX[words[col]]]=value
    return direction,{'orbit_rows':orbit_rows,'normal_columns':normal_cols,
                      'free_normal_column':free,'free_word':''.join(map(str,words[normal_cols[free]]))}

def analyze_relative(weight):
    a,b,s,h=sp.symbols('a b s h')
    point={a:-1,b:1,s:0,h:0}
    tensor=ore_tensor(a,b,s,h)
    original=base.potential([{((i+1)%3,(i+2)%3):1,((i+2)%3,(i+1)%3):1,
                              (3,3):-int(i==0)} for i in range(3)])
    assert tensor.subs(point)==original
    word_weight=lambda word:sum((0,1,-1,0)[letter] for letter in word)
    words=[word for word in base.WORDS if word_weight(word)==weight]
    assert len(words)==28
    cut_records=[];blocks=[]
    for left,right in [((0,1),(2,3)),((1,2),(3,0))]:
        record,block=cut_data(tensor,point,left,right,words,weight)
        cut_records.append(record);blocks.append(block)
    jacobian=blocks[0].col_join(blocks[1])
    orbit=orbit_columns(tensor,words,weight)
    assert matrix_factor(jacobian*orbit)==sp.zeros(24,4)
    orbit_rows=list(orbit.subs(point).T.rref()[1])
    assert len(orbit_rows)==4
    orbit_minor=sp.factor(orbit[orbit_rows,:].det())
    assert orbit_minor.subs(point)!=0
    normal_cols=[i for i in range(28) if i not in orbit_rows]
    normal=jacobian[:,normal_cols]
    assert normal.shape==(24,24)
    base_rank=normal.subs(point).rank()
    assert base_rank==21
    determinant=exact_det(normal)
    core=(a**4-1)*(b**4-1)*((a*b)**4-1)
    intrinsic=-core/(a**8 if weight==2 else b**8)
    assert sp.factor(determinant/orbit_minor-intrinsic)==0
    resonance=matrix_factor(normal.subs(b,-1/a))
    resonance_domain=DomainMatrix.from_Matrix(resonance)
    resonance_rank=resonance_domain.rank()
    assert resonance_rank==23
    resonance_cols=list(resonance_domain.rref()[1])
    resonance_rows=list(DomainMatrix.from_Matrix(resonance[:,resonance_cols].T).rref()[1])
    resonance_minor=exact_det(resonance.extract(resonance_rows,resonance_cols))
    assert resonance_minor!=0
    expected_minor=(a*a-1)**2*(a*a+1)**3*(a**(-12) if weight==2 else a*a)
    assert sp.factor(resonance_minor-expected_minor)==0
    numerator,denominator=sp.fraction(determinant)
    numerator_factors=sp.factor_list(numerator)[1]
    support_factors=[(str(factor),power) for factor,power in numerator_factors
                     if factor.subs(point)==0]
    unit_factors=[(str(factor),power) for factor,power in numerator_factors
                  if factor.subs(point)!=0]
    assert len(support_factors)==3 and all(power==1 for _,power in support_factors)
    local_support=sp.prod(factor**power for factor,power in numerator_factors if factor.subs(point)==0)
    assert sp.factor(local_support-(a+1)*(b-1)*(a*b+1))==0
    samples=[]
    for values in [(sp.Rational(-2),sp.Rational(1,2),1,1),
                   (sp.Rational(-2),sp.Rational(1,2),0,0),
                   (sp.Rational(-2),sp.Rational(2),1,1)]:
        samples.append({'parameters':list(map(str,values)),
                        'rank':normal.subs(dict(zip((a,b,s,h),values))).rank()})
    result={'status':'PASS','weight':weight,'word_dimension':28,
            'equation_dimension':24,'orbit_dimension':4,'normal_dimension':24,
            'base_normal_rank':base_rank,'schur_cuts':cut_records,
            'orbit_rows':orbit_rows,'orbit_minor':str(orbit_minor),
            'normal_columns':normal_cols,'relative_determinant':str(determinant),
            'determinant_divided_by_orbit_minor':str(sp.factor(determinant/orbit_minor)),
            'local_support_factors':support_factors,'numerator_units_at_base':unit_factors,
            'determinant_denominator':str(denominator),
            'rank_on_ab_plus_one':resonance_rank,
            'resonance_minor_rows':resonance_rows,'resonance_minor_cols':resonance_cols,
            'resonance_rank_23_minor':str(resonance_minor),'sample_ranks':samples,
            'words':[''.join(map(str,word)) for word in words],
            'relative_jacobian':[[str(value) for value in normal.row(i)] for i in range(24)],
            'scope':'Exact weight-restricted linearization; higher normal terms and nilpotent conclusions require separate proof.'}
    return result


def analyze_mixed():
    a,s,h=sp.symbols('a s h')
    tensor=ore_tensor(a,-1/a,s,h)
    point={a:-1,s:0,h:0}
    plus,plus_data=kernel_direction(tensor,point,2)
    minus,minus_data=kernel_direction(tensor,point,-2)
    z5=(positive_cycle((1,1,1,2))-positive_cycle((1,1,3,3))
        +positive_cycle((1,3,1,3))/2)
    z6=(positive_cycle((1,2,2,2))-positive_cycle((2,2,3,3))
        +positive_cycle((2,3,2,3))/2)
    assert plus.subs(point)==-z5 and minus.subs(point)==-z6
    words=[word for word in base.WORDS if sum((0,1,-1,0)[x] for x in word)==0]
    assert len(words)==70
    linear_blocks=[];mixed_blocks=[];full_cuts=[]
    for left,right in [((0,1),(2,3)),((1,2),(3,0))]:
        cut,linear=cut_data(tensor,point,left,right,words,0,details=True)
        dm=base.flatten(plus,left,right)
        dn=base.flatten(minus,left,right)
        rows,cols=cut['pivot_rows'],cut['pivot_cols']
        u,v,inv=cut['u'],cut['v'],cut['inverse']
        mixed=-u*dm[:,cols]*inv*dn[rows,:]*v-u*dn[:,cols]*inv*dm[rows,:]*v
        assert matrix_factor(u*dm*v)==sp.zeros(10,10)
        assert matrix_factor(u*dn*v)==sp.zeros(10,10)
        linear_blocks.append(linear)
        mixed_blocks.append(sp.Matrix([mixed[i,j] for i,j in cut['active_rows']]))
        full_cuts.append((cut,mixed,left,right))
    linear=linear_blocks[0].col_join(linear_blocks[1])
    mixed=matrix_factor(mixed_blocks[0].col_join(mixed_blocks[1]))
    domain=DomainMatrix.from_Matrix(linear).to_field()
    rank=domain.rank()
    cokernel=domain.transpose().nullspace().to_Matrix()
    obstruction=matrix_factor(cokernel*mixed)
    assert rank==47 and cokernel.shape==(5,52)
    nonzero=[str(value) for value in obstruction if value!=0]
    assert not nonzero, "The mixed obstruction must vanish on ab=-1."
    correction=None
    if not nonzero:
        augmented=DomainMatrix.from_Matrix(linear.row_join(mixed)).to_field()
        reduced,pivots=augmented.rref()
        assert len(pivots)==rank and 70 not in pivots
        pivot_rows=list(DomainMatrix.from_Matrix(linear[:,list(pivots)].T).to_field().rref()[1])
        pivot_minor=exact_det(linear.extract(pivot_rows,list(pivots)))
        assert pivot_minor!=0
        reduced=reduced.to_Matrix()
        correction=sp.zeros(70,1)
        for row,col in enumerate(pivots):correction[col]=-reduced[row,70]
        correction=matrix_factor(correction)
        assert matrix_factor(linear*correction+mixed)==sp.zeros(52,1)
        full_correction=sp.zeros(256,1)
        for word,value in zip(words,correction):full_correction[base.INDEX[word]]=value
        for cut,mixed_matrix,left,right in full_cuts:
            dm=base.flatten(full_correction,left,right)
            assert matrix_factor(cut['u']*dm*cut['v']+mixed_matrix)==sp.zeros(10,10)
        assert full_correction.subs(point)==sp.zeros(256,1)
        # Normalized first-torus action: s has weight2, h weight1;
        # the nilpotent coefficients both have weight-1.
        for direction,offset in [(plus,0),(minus,0),(full_correction,1)]:
            for word,value in zip(base.WORDS,direction):
                if value:
                    for powers,_ in sp.Poly(value,s,h).terms():
                        assert 2*powers[0]+powers[1]==word.count(0)+offset
        all_values=list(plus)+list(minus)+list(correction)
        denominator=sp.factor(sp.lcm([sp.denom(value) for value in all_values if value]))
        assert sp.factor(denominator-a**3*(a*a+1)**2)==0
    result={'status':'PASS','resonance':'b=-1/a','normalizations':{'plus':plus_data,'minus':minus_data},
            'weight_zero_word_dimension':70,'weight_zero_equation_dimension':52,
            'weight_zero_linear_rank':rank,'weight_zero_cokernel_dimension':5,
            'mixed_obstruction_nonzero':bool(nonzero),
            'mixed_obstruction_entries':[str(value) for value in obstruction],
            'full_200_mixed_equations_vanish':not bool(nonzero),
            'base_tangent_directions':{'plus':'-z5','minus':'-z6'},
            'coefficient_common_denominator':str(denominator) if correction is not None else None,
            'denominator_value_at_a_minus_one':str(denominator.subs(a,-1)) if correction is not None else None,
            'coefficient_torus_homogeneity_checked':correction is not None,
            'mixed_pivot_columns':list(pivots) if correction is not None else None,
            'mixed_pivot_rows':pivot_rows if correction is not None else None,
            'mixed_rank_47_minor':str(pivot_minor) if correction is not None else None,
            'plus_direction':{''.join(map(str,word)):str(value) for word,value in zip(base.WORDS,plus) if value},
            'minus_direction':{''.join(map(str,word)):str(value) for word,value in zip(base.WORDS,minus) if value},
            'mixed_correction':None if correction is None else {''.join(map(str,word)):str(value)
                                  for word,value in zip(words,correction) if value},
            'scope':'Exact rank-six family over nilpotents alpha^2=beta^2=0, regular at the original base point. Descent to the generic T30 nilradical requires the separate Rees argument.'}
    return result


def verify_five_tangent(mixed):
    a,s,h=sp.symbols('a s h')
    point={a:-1,s:0,h:0}
    tensor=ore_tensor(a,-1/a,s,h)
    z0=base.potential([{(0,0):1},{},{}])
    z12=base.potential([{(3,0):-sp.Rational(1,2),(0,3):-sp.Rational(1,2)},{},{}])
    z5=positive_cycle((1,1,1,2))-positive_cycle((1,1,3,3))+positive_cycle((1,3,1,3))/2
    z6=positive_cycle((1,2,2,2))-positive_cycle((2,2,3,3))+positive_cycle((2,3,2,3))/2
    squarefree=sp.Matrix.hstack(*(cyclic(word) for word in
                  [(0,1,2,3),(0,1,3,2),(0,2,1,3),(0,2,3,1),(0,3,1,2),(0,3,2,1)]))
    y=squarefree*sp.Matrix([-1,1,1,-1,-1,1])
    d=squarefree*sp.Matrix([1,2,-1,-2,1,-1])/4
    def read_vector(key):
        return sp.Matrix([sp.sympify(mixed[key].get(''.join(map(str,word)),'0')).subs(point)
                          for word in base.WORDS])
    derivatives=sp.Matrix.hstack(tensor.diff(a).subs(point),tensor.diff(s).subs(point),
                                 tensor.diff(h).subs(point),read_vector('plus_direction'),
                                 read_vector('minus_direction'))
    frame=sp.Matrix.hstack(z0,z12,z5,z6,y+4*d)
    coefficients=sp.Matrix([[0,1,0,0,0],[0,0,1,0,0],[0,0,0,-1,0],
                            [0,0,0,0,-1],[-sp.Rational(1,3),0,0,0,0]])
    assert derivatives==frame*coefficients
    assert frame.rank()==5 and coefficients.det()==-sp.Rational(1,3)
    return {'source_parameters':['c=a+1','s','h','alpha','beta'],
            'target_directions':['z0','z12','z5','z6','y+4d'],
            'coefficient_matrix':[[str(value) for value in coefficients.row(i)] for i in range(5)],
            'determinant':'-1/3','equality':'All 256 tensor coefficients, before quotienting by orbit.'}


def verify_reversal_intersection(mixed):
    """Check two coefficient functionals on the adjusted opposite swaps."""
    from verify_central_pbw_bisymmetric import gamma, permute

    a, s, h = sp.symbols("a s h")
    tensor = ore_tensor(a, -1/a, s, h)
    base_tensor = gamma(tensor.subs(a, -1))
    resonance_derivative = gamma(tensor.diff(a).subs(a, -1))

    def read(key):
        return gamma(sp.Matrix([
            sp.sympify(mixed[key].get("".join(map(str, word)), "0")).subs(a, -1)
            for word in base.WORDS
        ]))

    plus = read("plus_direction")
    minus = read("minus_direction")
    correction = read("mixed_correction")

    def act(vector, slot, target, source):
        result = sp.zeros(256, 1)
        for word, coefficient in zip(base.WORDS, vector):
            if word[slot] == source:
                new_word = word[:slot] + (target,) + word[slot+1:]
                result[base.INDEX[new_word]] += coefficient
        return result

    swap02, swap13 = (2, 1, 0, 3), (0, 3, 2, 1)

    def anti(vector, swap):
        return matrix_factor(vector - permute(vector, swap))

    assert anti(base_tensor, swap02).is_zero_matrix
    assert anti(base_tensor, swap13).is_zero_matrix
    assert anti(plus, swap13).is_zero_matrix
    assert anti(minus, swap13).is_zero_matrix
    assert anti(plus+h*act(base_tensor, 0, 1, 2), swap02).is_zero_matrix
    assert anti(minus+h*act(base_tensor, 0, 2, 1), swap02).is_zero_matrix
    normalized02 = correction + h*act(minus, 0, 1, 2) + h*act(plus, 0, 2, 1)

    def difference(vector, first, second):
        return sp.factor(vector[base.INDEX[first]] - vector[base.INDEX[second]])

    checks = [
        (0, swap02, (1, 0, 3, 2), (1, 2, 3, 0), normalized02, 0, -h**2),
        (1, swap13, (1, 0, 2, 3), (2, 0, 1, 3), correction, 4, 2*h**2),
    ]
    squarefree = sp.Matrix.hstack(*(cyclic(word) for word in [
        (0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 1, 3),
        (0, 2, 3, 1), (0, 3, 1, 2), (0, 3, 2, 1),
    ]))
    y = gamma(squarefree * sp.Matrix([-1, 1, 1, -1, -1, 1]))
    d = gamma(squarefree * sp.Matrix([1, 2, -1, -2, 1, -1])/4)
    for index, (slot, swap, first, second, vector, derivative, obstruction) in enumerate(checks):
        assert [difference(anti(direction, swap), first, second) for direction in (y, d)] == [
            [-4, 1], [-4, -2],
        ][index]
        for target in range(4):
            for source in range(4):
                assert difference(anti(act(base_tensor, slot, target, source), swap),
                                  first, second) == 0
        assert difference(anti(resonance_derivative, swap), first, second) == derivative
        assert difference(anti(vector, swap), first, second) == obstruction
    return {"swap02": {"resonance": 0, "mixed": "-h**2"},
            "swap13": {"resonance": 4, "mixed": "2*h**2"}}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    plus=analyze_relative(2)
    minus=analyze_relative(-2)
    mixed=analyze_mixed()
    tangent=verify_five_tangent(mixed)
    reversal=verify_reversal_intersection(mixed)
    result={'status':'PASS','relative_plus':plus,'relative_minus':minus,
            'mixed_nil_family':mixed,'five_tangent':tangent,'reversal_intersection':reversal,
            'scope':'Finite exact tensor/Jacobian/nilpotent-family certificate. Formal quotient and generic Rees-ring conclusions are proved in the manuscript.'}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    keys=['weight','word_dimension','equation_dimension','orbit_dimension','normal_dimension',
          'base_normal_rank','orbit_minor','determinant_divided_by_orbit_minor','local_support_factors',
          'rank_on_ab_plus_one','resonance_rank_23_minor']
    summary={'status':'PASS','relative_blocks':[{key:item[key] for key in keys} for item in [plus,minus]],
             'mixed':{key:mixed[key] for key in ['weight_zero_word_dimension','weight_zero_equation_dimension',
                    'weight_zero_linear_rank','weight_zero_cokernel_dimension','mixed_obstruction_entries',
                    'full_200_mixed_equations_vanish','coefficient_common_denominator',
                    'denominator_value_at_a_minus_one','coefficient_torus_homogeneity_checked']},
             'five_tangent':tangent,'reversal_intersection':reversal,'scope':result['scope']}
    print(json.dumps(summary,separators=(',',':')))


if __name__=='__main__':main()
