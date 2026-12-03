#!/usr/bin/env python3
"""Uniform original 4/24 relations for the cuspidal j=1,d=2 (3,1) model.

2026-12-03 / v1.  Rebuild the original twelve-section model, impose the
separately proved trace and pencil conditions, and use determinant-one
row shears before fixed constant pivots.  The parameter ring is the full
polynomial ring in gamma,j11,j12,j21,lam,rho: no parameter is inverted.
Every original row and every distinguished free coordinate is checked.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import flint
import sympy as sp

import cubic_cone_genus_two_cusp_one_two as source
from cubic_cone_genus_two_flint_kernel import (
    sympy_to_flint, verify_original_operator)
from cubic_cone_genus_two_prescribed_kernel_flint import prescribed_kernel_flint


PIVOTS = {
    1: [(21,19),(0,5),(1,0),(5,2),(4,7),(7,8),(15,17),(8,3),
        (12,12),(16,9),(20,14),(14,13),(18,16),(11,15),(17,4),(10,6)],
    2: [(47,59),(0,15),(1,0),(12,9),(5,17),(6,2),(27,54),(46,44),
        (9,18),(11,24),(22,39),(16,10),(10,3),(14,45),(24,19),(15,25),
        (20,27),(29,46),(36,23),(25,4),(33,28),(39,50),(21,47),(41,56),
        (42,29),(31,11),(26,40),(30,26),(37,49),(43,14),(40,43),
        (44,53),(34,13),(38,41),(13,16),(28,20)],
}


def construct_frames(degrees=(1,2)):
    """Return original data and complete polynomial relation frames.

    frames[d]['matrix'] evaluates all original relations, with four rows
    corresponding to the old-kernel basis and 4 or 24 relation columns.
    No previously calculated matrix or frame is read.
    """
    data = source.reduced_model()
    parameters = data['parameters']
    context = flint.fmpq_mpoly_ctx.get(tuple(map(str,parameters)), 'lex')
    frames = {}
    for degree in degrees:
        operator,powers,denominator,monomials = source.relation_operator(data,degree)
        assert denominator == 1
        assert operator.shape == ((22,20) if degree == 1 else (48,60))
        shear = sp.eye(operator.rows)
        if degree == 1:
            shear[10,3] = source.gamma
        elif degree == 2:
            shear[13,4] = 2*source.gamma
            shear[28,19] = source.gamma
        else:
            raise ValueError('Only the complete low-degree frames are certified')
        assert shear.det() == 1
        transformed = (shear*operator).applyfunc(sp.expand)
        frame,certificate = prescribed_kernel_flint(
            transformed,parameters,PIVOTS[degree])
        assert certificate['rank'] == (16 if degree == 1 else 36)
        assert certificate['determinant'] == 1
        assert frame.shape == ((4,20) if degree == 1 else (24,60))
        assert all(value == 1 for value in certificate['free_coordinates'])
        native_frame = [[sympy_to_flint(x,parameters,context) for x in row]
                        for row in frame.tolist()]
        verify_original_operator(operator,native_frame,parameters,context)
        count = len(powers)
        Y = data['variables']
        evaluation = sp.Matrix(4,frame.rows,lambda i,q:
            sp.expand(sum(frame[q,count*i+k]*sp.prod(Y[z] for z in indices)
                          for k,indices in enumerate(powers))))
        frames[degree] = dict(operator=operator,powers=powers,
            denominator=denominator,monomials=monomials,
            row_shear=shear,transformed_operator=transformed,
            frame=frame,certificate=certificate,
            matrix=evaluation,normalized_matrix=evaluation)
    return data,frames


def verify():
    data,frames = construct_frames()
    result = dict(parameters=list(map(str,data['parameters'])),
        parameter_ring='QQ[gamma,j11,j12,j21,lam,rho]',
        no_parameter_is_inverted=True,
        includes_infinite_mother_rho_zero=True,
        includes_negative_section_point_lambda_zero=True,
        includes_zero_jet_gamma_and_all_joint_degeneracies=True,
        scope='Original trace-reduced centered (3,1) H5; actual-window consequences are conditional',
        degrees={})
    for degree,entry in frames.items():
        certificate = entry['certificate']
        result['degrees'][str(degree)] = dict(
            original_shape=list(entry['operator'].shape),
            rank=certificate['rank'],kernel_dimension=entry['frame'].rows,
            row_shear_determinant=1,
            transformed_maximal_nonzero_minor=1,
            free_coordinates=[str(x) for x in certificate['free_coordinates']],
            all_original_kernel_rows_verified=True,
            complete_free_kernel_on_entire_affine_base=True,
            pivot_pairs=PIVOTS[degree])
        print('cusp (3,1): original R'+str(degree),
              'rank',certificate['rank'],'complete kernel',entry['frame'].rows,
              'over all six affine parameters PASS',flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args = parser.parse_args()
    result = verify()
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True)
        args.json.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
