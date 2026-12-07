#!/usr/bin/env python3
"""Exact all-order support-one Ore family and transverse differential."""
from pathlib import Path
import argparse
import json
import sympy as sp

import verify_central_pbw_rank_six_tangent as base
import verify_central_pbw_obstructions as old


def cyclic_basis(multisets):
    remaining = {word for word in base.WORDS if tuple(sorted(word)) in multisets}
    result = []
    while remaining:
        word = min(remaining)
        orbit = {}
        current = word
        consistent = True
        for i in range(4):
            coefficient = (-1)**i
            if current in orbit and orbit[current] != coefficient:
                consistent = False
            orbit[current] = coefficient
            remaining.discard(current)
            current = current[1:]+current[:1]
        if consistent:
            vector = sp.zeros(256, 1)
            for current, coefficient in orbit.items():
                vector[base.INDEX[current]] = coefficient
            result.append(vector)
    return sp.Matrix.hstack(*result)


def first_pair_reduction(matrix, rules):
    values = {}
    for word in base.WORDS:
        for pair, coefficient in rules.get(word[:2], {word[:2]: 1}).items():
            output = pair+word[2:]
            if output not in values:
                values[output] = sp.zeros(1, matrix.cols)
            values[output] += coefficient*matrix[base.INDEX[word], :]
    return sp.Matrix.vstack(*(values[word] for word in sorted(values)))


def original_tensor():
    return base.potential([{((i+1)%3,(i+2)%3):1,
                            ((i+2)%3,(i+1)%3):1,(3,3):-int(i==0)} for i in range(3)])


def project(matrix):
    # Four vectors from the frozen certificate, regenerated without its JSON.
    squarefree = cyclic_basis({(0,1,2,3)})
    y = squarefree*sp.Matrix([-1,1,1,-1,-1,1])
    d = squarefree*sp.Matrix([1,2,-1,-2,1,-1])/4
    s = base.potential([{(0,0):1},{},{}])
    h = base.potential([{(3,0):-sp.Rational(1,2),(0,3):-sp.Rational(1,2)},{},{}])
    transverse = s.row_join(y).row_join(h).row_join(d)
    orbit = old.orbit_matrix(original_tensor())
    frame = orbit.row_join(transverse)
    rows = list(frame.T.rref()[1])
    assert orbit.cols==59 and frame.cols==63 and len(rows)==63
    inverse = frame.extract(rows,range(63)).inv()
    coefficients = inverse*matrix.extract(rows,range(matrix.cols))
    assert frame*coefficients == matrix
    return coefficients[59:,:]


def reduce_word(word,rules):
    for i in range(len(word)-1):
        if word[i:i+2] in rules:
            result = {}
            for pair,coefficient in rules[word[i:i+2]].items():
                for output,value in reduce_word(word[:i]+pair+word[i+2:],rules).items():
                    result[output] = result.get(output,0)+coefficient*value
            return {output:sp.factor(value) for output,value in result.items() if value!=0}
    return {word:sp.S.One}


def overlap_reduction(word,position,rules):
    result = {}
    for pair,coefficient in rules[word[position:position+2]].items():
        for output,value in reduce_word(word[:position]+pair+word[position+2:],rules).items():
            result[output] = result.get(output,0)+coefficient*value
    return {output:sp.factor(value) for output,value in result.items() if sp.factor(value)!=0}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    a,b,s,h = sp.symbols("a b s h")
    rules = {(3,0):{(0,3):1},(1,0):{(0,1):a},(1,3):{(3,1):b},
             (2,0):{(0,2):1/a},(2,3):{(3,2):1/b},
             (2,1):{(1,2):a*b,(0,0):-s,(0,3):h,(3,3):1}}
    overlaps = [(2,1,3),(2,1,0),(2,3,0),(1,3,0)]
    assert all(overlap_reduction(word,0,rules)==overlap_reduction(word,1,rules) for word in overlaps)
    candidates = cyclic_basis({(0,1,2,3),(0,0,0,3),(0,3,3,3),(0,0,3,3)})
    reduced = first_pair_reduction(candidates,rules)
    kernel = reduced.nullspace()
    assert len(kernel)==1
    tensor = candidates*kernel[0]
    tensor /= tensor[base.INDEX[(3,0,1,2)]]
    tensor = tensor.applyfunc(sp.factor)
    assert first_pair_reduction(tensor,rules).applyfunc(sp.factor)==sp.zeros(reduced.rows,1)
    point = {a:-1,b:1,s:0,h:0}
    assert tensor.subs(point)==original_tensor()
    derivatives = tensor.jacobian([a,b,s,h]).subs(point)
    projection = project(derivatives)
    assert projection.rank()==4
    allowed = [0,11,12,18]
    expected = sp.Matrix([[0,0,1,0],[-sp.Rational(1,2),sp.Rational(1,6),0,0],
                          [0,0,0,1],[0,-sp.Rational(4,3),0,0]])
    assert projection==expected
    minor = projection.det()
    result = {"status":"PASS","parameters":["a","b","s","h"],
              "cyclic_candidate_dimension":candidates.cols,"top_tensor_kernel_dimension":len(kernel),
              "normalized_top_tensor":{"".join(map(str,word)):str(value)
                                       for word,value in zip(base.WORDS,tensor) if value},
              "transverse_coordinates":["z0","y","z12","d"],
              "transverse_projection":[[str(value) for value in projection[row,:]] for row in range(4)],
              "transverse_rank":4,"minor_rows":allowed,"minor":str(minor),
              "quadratic_PBW_overlap_count":len(overlaps),
              "scope":"Exact all-order cyclic tensor and Ore-family tangent; no full formal branch assertion."}
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({key:value for key,value in result.items() if key!="normalized_top_tensor"},separators=(",",":")))


if __name__=="__main__":
    main()
