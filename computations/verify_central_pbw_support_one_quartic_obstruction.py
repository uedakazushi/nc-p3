#!/usr/bin/env python3
"""Exact fourth obstruction on the five-variable quadratic component.

Reuses the full rational basis certificate produced by
verify_central_pbw_support_one_obstructions.py --output PATH.
Does not repeat its 19-variable quadratic Schur calculation.
"""
from itertools import combinations_with_replacement
from pathlib import Path
import argparse
import json
import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as old


def reflect(matrix):
    letters=(0,2,1,3)
    result=sp.zeros(256,matrix.cols)
    for word in base.WORDS:
        result[base.INDEX[tuple(letters[i] for i in word)],:]=matrix[base.INDEX[word],:]
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--certificate',required=True,type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    source=json.loads(args.certificate.read_text())
    assert source['linear_rank']==178 and source['quadratic_span_rank']==17
    vectors=sp.Matrix(256,19,lambda row,col:sp.Rational(source["transverse_basis"][col].get("".join(map(str,base.WORDS[row])),"0")))
    family=sp.Matrix.hstack(vectors[:,0],vectors[:,12],vectors[:,5],vectors[:,6],vectors[:,11]+4*vectors[:,18])
    variables=sp.symbols("s h A B v")
    variable_weights=[(2,0),(1,0),(-1,2),(-1,-2),(0,0)]
    letter_weights=[(1,0),(0,1),(0,-1),(0,0)]
    word_weights=[(sum(letter_weights[x][0] for x in word)-1,sum(letter_weights[x][1] for x in word)) for word in base.WORDS]
    tensor=base.potential([{((i+1)%3,(i+2)%3):1,((i+2)%3,(i+1)%3):1,(3,3):-int(i==0)} for i in range(3)])
    cuts=[old.schur_data(tensor,(0,1),(2,3)),old.schur_data(tensor,(1,2),(3,0))]
    linear=cuts[0]['linear'].col_join(cuts[1]['linear'])
    assert linear*vectors==sp.zeros(200,19)
    assert old.orbit_matrix(tensor).row_join(vectors).rank()==78
    cols=list(linear.rref()[1])
    rows=list(linear[:,cols].T.rref()[1])
    assert len(cols)==178
    inverse=linear.extract(rows,cols).inv()
    cokernel=sp.Matrix.hstack(*linear.T.nullspace()).T
    pairs=list(combinations_with_replacement(range(5),2))
    cubic=list(combinations_with_replacement(range(5),3))
    quadratic_blocks=[]
    for cut in cuts:
        left=[]
        right=[]
        for i in range(5):
            dm=base.flatten(family[:,i],cut['left'],cut['right'])
            left.append(cut['u']*dm[:,cut['cols']]*cut['inverse'])
            right.append(dm[cut['rows'],:]*cut['v'])
        blocks=[]
        for i,j in pairs:
            value=-left[i]*right[j]
            if i!=j:value-=left[j]*right[i]
            blocks.append(sp.Matrix(list(value)))
        quadratic_blocks.append(sp.Matrix.hstack(*blocks))
    quadratic=quadratic_blocks[0].col_join(quadratic_blocks[1])
    assert cokernel*quadratic==sp.zeros(22,15)
    second=sp.zeros(256,15)
    solved=-inverse*quadratic[rows,:]
    for local,index in enumerate(cols):second[index,:]=solved[local,:]
    assert linear*second+quadratic==sp.zeros(200,15)

    # Average the order-two correction under the exact residual action.
    for column,(i,j) in enumerate(pairs):
        target=(variable_weights[i][0]+variable_weights[j][0],variable_weights[i][1]+variable_weights[j][1])
        for row,weight in enumerate(word_weights):
            if weight!=target:second[row,column]=0
    parameter_swap=[0,1,3,2,4]
    parameter_sign=[1,1,1,1,-1]
    reflected=reflect(second)
    averaged=sp.zeros(256,15)
    for column,(i,j) in enumerate(pairs):
        target=pairs.index(tuple(sorted((parameter_swap[i],parameter_swap[j]))))
        averaged[:,target]=parameter_sign[i]*parameter_sign[j]*reflected[:,column]
    second=(second+averaged)/2
    rot_sign=[1,-1,1,1,1]
    averaged=sp.zeros(256,15)
    rotated=second
    for power in range(4):
        for column,(i,j) in enumerate(pairs):
            averaged[:,column]+=(rot_sign[i]*rot_sign[j])**power*rotated[:,column]/4
        rotated=old.rotation(rotated)
    second=averaged
    assert linear*second+quadratic==sp.zeros(200,15)

    first_polynomial=family*sp.Matrix(variables)
    second_polynomial=second*sp.Matrix([variables[i]*variables[j] for i,j in pairs])
    cubic_blocks=[]
    for cut in cuts:
        dm=base.flatten(first_polynomial,cut['left'],cut['right'])
        dn=base.flatten(second_polynomial,cut['left'],cut['right'])
        a1=dm.extract(cut['rows'],cut['cols'])
        b1=dm[cut['rows'],:]*cut['v']
        c1=cut['u']*dm[:,cut['cols']]
        b2=dn[cut['rows'],:]*cut['v']
        c2=cut['u']*dn[:,cut['cols']]
        inv=cut['inverse']
        value=-c1*inv*b2-c2*inv*b1+c1*inv*a1*inv*b1
        cubic_blocks.append(sp.Matrix(list(value)))
    obstruction=(cokernel*cubic_blocks[0].col_join(cubic_blocks[1])).applyfunc(sp.factor)
    coefficient_matrix=sp.Matrix([[sp.Poly(form,*variables).coeff_monomial(variables[i]*variables[j]*variables[k])
                                  for i,j,k in cubic] for form in obstruction])
    reduced,pivots=coefficient_matrix.rref()
    forms=[sp.factor(sum(reduced[row,column]*variables[i]*variables[j]*variables[k]
                         for column,(i,j,k) in enumerate(cubic))) for row in range(len(pivots))]
    assert not forms

    # At degree three, the only H x rotation equivariant normal graph
    # coefficient is v^3 times the d direction.  Keep its coefficient free.
    def coefficients(polynomials,monomials):
        products=[sp.prod(variables[i] for i in term) for term in monomials]
        return sp.Matrix([[sp.Poly(form,*variables).coeff_monomial(product) for product in products]
                          for form in polynomials])
    third_rhs=coefficients(cubic_blocks[0].col_join(cubic_blocks[1]),cubic)
    third=sp.zeros(256,len(cubic))
    solved=-inverse*third_rhs[rows,:]
    for local,index in enumerate(cols):third[index,:]=solved[local,:]
    for column,term in enumerate(cubic):
        target=tuple(sum(variable_weights[i][k] for i in term) for k in range(2))
        for row,weight in enumerate(word_weights):
            if weight!=target:third[row,column]=0
    reflected=reflect(third)
    averaged=sp.zeros(256,len(cubic))
    for column,term in enumerate(cubic):
        target=cubic.index(tuple(sorted(parameter_swap[i] for i in term)))
        averaged[:,target]=sp.prod(parameter_sign[i] for i in term)*reflected[:,column]
    third=(third+averaged)/2
    averaged=sp.zeros(256,len(cubic))
    rotated=third
    for power in range(4):
        for column,term in enumerate(cubic):
            averaged[:,column]+=sp.prod(rot_sign[i] for i in term)**power*rotated[:,column]/4
        rotated=old.rotation(rotated)
    third=averaged
    assert linear*third+third_rhs==sp.zeros(200,len(cubic))
    third_polynomial=third*sp.Matrix([sp.prod(variables[i] for i in term) for term in cubic])
    free_third=vectors[:,18]*variables[4]**3
    quartic_blocks=[]
    influence_blocks=[]
    for cut in cuts:
        dm=base.flatten(first_polynomial,cut['left'],cut['right'])
        dn=base.flatten(second_polynomial,cut['left'],cut['right'])
        dp=base.flatten(third_polynomial,cut['left'],cut['right'])
        df=base.flatten(free_third,cut['left'],cut['right'])
        inv=cut['inverse']
        a1=dm.extract(cut['rows'],cut['cols'])
        a2=dn.extract(cut['rows'],cut['cols'])
        b1=dm[cut['rows'],:]*cut['v']; c1=cut['u']*dm[:,cut['cols']]
        b2=dn[cut['rows'],:]*cut['v']; c2=cut['u']*dn[:,cut['cols']]
        b3=dp[cut['rows'],:]*cut['v']; c3=cut['u']*dp[:,cut['cols']]
        bf=df[cut['rows'],:]*cut['v']; cf=cut['u']*df[:,cut['cols']]
        value=(-c1*inv*b3-c2*inv*b2-c3*inv*b1
               +c1*inv*a1*inv*b2+c1*inv*a2*inv*b1+c2*inv*a1*inv*b1
               -c1*inv*a1*inv*a1*inv*b1)
        quartic_blocks.append(sp.Matrix(list(value)))
        influence_blocks.append(sp.Matrix(list(-c1*inv*bf-cf*inv*b1)))
    quartic=list(combinations_with_replacement(range(5),4))
    fourth=coefficients((cokernel*quartic_blocks[0].col_join(quartic_blocks[1])).applyfunc(sp.expand),quartic)
    influence=coefficients(cokernel*influence_blocks[0].col_join(influence_blocks[1]),quartic)
    nonzero=[(i,j) for i in range(22) for j in range(len(quartic)) if influence[i,j]]
    coefficient=-fourth[nonzero[0][0],nonzero[0][1]]/influence[nonzero[0][0],nonzero[0][1]] if nonzero else sp.S.Zero
    residual=fourth+coefficient*influence
    fourth_reduced,fourth_pivots=residual.rref()
    fourth_forms=[sp.factor(sum(fourth_reduced[row,column]*sp.prod(variables[i] for i in term)
                               for column,term in enumerate(quartic))) for row in range(len(fourth_pivots))]
    pivot_pairs=[(1,18),(2,18),(3,18),(4,18),(5,11),(6,11),(7,11),(8,11),
                 (9,11),(10,11),(11,15),(11,16),(11,17),(12,15),(13,18),(14,18),(15,18)]
    quadratic_image=[]
    for i,j in pivot_pairs:
        values=[]
        for cut in cuts:
            di=base.flatten(vectors[:,i],cut['left'],cut['right'])
            dj=base.flatten(vectors[:,j],cut['left'],cut['right'])
            value=(-cut['u']*di[:,cut['cols']]*cut['inverse']*dj[cut['rows'],:]*cut['v']
                   -cut['u']*dj[:,cut['cols']]*cut['inverse']*di[cut['rows'],:]*cut['v'])
            values.append(sp.Matrix(list(value)))
        quadratic_image.append(cokernel*values[0].col_join(values[1]))
    image=sp.Matrix.hstack(*quadratic_image)
    assert image.rank()==17
    beyond_quadratic=sp.Matrix.hstack(*image.T.nullspace()).T
    assert beyond_quadratic.shape==(5,22)
    primitive=beyond_quadratic*fourth
    primitive_reduced,primitive_pivots=primitive.rref()
    primitive_forms=[sp.factor(sum(primitive_reduced[row,column]*sp.prod(variables[i] for i in term)
                                  for column,term in enumerate(quartic))) for row in range(len(primitive_pivots))]
    assert primitive_forms==[variables[2]**2*variables[1]*variables[4],variables[3]**2*variables[1]*variables[4]]
    assert beyond_quadratic*influence==sp.zeros(5,len(quartic))
    normal_indices=[1,2,3,4,7,8,9,10,13,14,15,16,17,18]
    generic_direction=sum((family[:,i] for i in range(5)),sp.zeros(256,1))
    normal_derivatives=[]
    for i in normal_indices:
        values=[]
        for cut in cuts:
            di=base.flatten(generic_direction,cut['left'],cut['right'])
            dj=base.flatten(vectors[:,i],cut['left'],cut['right'])
            value=(-cut['u']*di[:,cut['cols']]*cut['inverse']*dj[cut['rows'],:]*cut['v']
                   -cut['u']*dj[:,cut['cols']]*cut['inverse']*di[cut['rows'],:]*cut['v'])
            values.append(sp.Matrix(list(value)))
        normal_derivatives.append(cokernel*values[0].col_join(values[1]))
    normal_matrix=sp.Matrix.hstack(*normal_derivatives)
    assert normal_matrix.rank()==14
    z=sp.symbols('z0:19')
    y,d=z[11],z[18]
    dd=list(z[1:5])+[z[13],z[14]]
    aa=[z[5],z[6]]
    cc=list(z[7:11])+[z[16],z[17]]
    q=2*z[12]*z[15]-z[13]*z[17]+z[14]*z[16]
    forms2=[d*x for x in dd]+[(d-4*y)*x for x in aa]+[(d+8*y)*x for x in cc]+[d*z[15],y*z[15],q]
    substitution={value:0 for value in z}
    substitution.update({z[0]:variables[0],z[12]:variables[1],z[5]:variables[2],z[6]:variables[3],
                         z[11]:variables[4],z[18]:4*variables[4]})
    normal_variables=dd+cc+[z[15],z[18]]
    selected_rows=list(range(6))+list(range(8,14))+[15,6]
    normal_minor=sp.factor(sp.Matrix([[sp.diff(forms2[row],variable).subs(substitution)
                                      for variable in normal_variables] for row in selected_rows]).det())
    assert normal_minor==4**6*12**6*variables[2]*variables[4]**13
    result={'status':'PASS','source_variables':list(map(str,variables)),
            'quadratic_correction_strictly_equivariant':True,
            'cubic_obstruction_rank':len(pivots),'basis_cubic_obstructions':list(map(str,forms)),
            'normal_third_v_cubed_d_coefficient':str(coefficient),
            'quartic_residual_obstruction_rank':len(fourth_pivots),
            'quartic_residual_obstruction_basis':list(map(str,fourth_forms)),
            'quartic_obstruction_mod_full_quadratic_image':list(map(str,primitive_forms)),
            'full_quadratic_image_dimension':17,
            'normal_quadratic_derivative_generic_rank':14,
            'new_quartic_image_dimension':len(primitive_pivots),
            'symbolic_normal_minor':str(normal_minor),
            'quadratic_image_quotient_matrix':[[str(value) for value in beyond_quadratic.row(i)] for i in range(5)],
            'second_correction':[{''.join(map(str,word)):str(second[row,column]) for row,word in enumerate(base.WORDS) if second[row,column]}
                                 for column in range(15)],
            'scope':'Order-three lifting and choice-independent primitive fourth obstruction. Full tangent-cone or formal-ring classification is not asserted by the computation.'}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    omitted={'second_correction','quadratic_image_quotient_matrix'}
    print(json.dumps({key:value for key,value in result.items() if key not in omitted},separators=(',',':')))


if __name__=='__main__':main()
