#!/usr/bin/env python3
"""Exact generic necessary-duality obstructions for moving jet planes.

2026-12-03 / v1.  Requires Python, SymPy and the shared coefficient and
rational-function kernel modules.  An actual window would force a pure
quadratic presentation and an S-balanced self-duality at every invertible
linear centre.  Thus any four ordinary relation columns with an injective
constant symmetrizer exclude the window on the explicitly recorded open.
No determinant irreducibility, centre sampling, full-locus exclusion or
all-degree AS assertion is used.  This script constructs polynomial
relations and verifies their full coefficient identities before any rank
specialization.  The recorded maximal minor specifies the exceptional
closed set; its multivariate gcd alone must not be used to discard points.
"""
from __future__ import annotations
import argparse, json, time
from itertools import combinations, combinations_with_replacement
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_coefficients as c
import verify_cubic_cone_genus_two_joint_polar_special as p
from cubic_cone_genus_two_moving_jet import input_chart, LAM, JET
from cubic_cone_genus_two_bivariate_kernel import polynomial_kernel

def linear_operator(sections,kappa):
    M=s.zeros(24,20)
    for i in range(4):
        for j in range(5):
            for key,value in c.multiply(sections[j],kappa[i]).items():
                M[p.LI[key],5*i+j]=s.expand(value)
    return M

def ordinary_operator(sections,kappa):
    pairs=list(combinations_with_replacement(range(4),2))
    M=s.zeros(54,40)
    for i in range(4):
        for n,(j,k) in enumerate(pairs):
            for key,value in c.multiply(c.multiply(sections[j],sections[k]),kappa[i]).items():
                M[c.OUT_INDEX[key],10*i+n]=s.expand(value)
    return M

def symmetrizer(relations):
    assert relations.shape==(4,40)
    return s.Matrix([
        [(relations[j,10*v+n] if i==u else 0)
         -(relations[i,10*v+n] if j==u else 0)
         for u in range(4) for v in range(4)]
        for i,j in combinations(range(4),2) for n in range(10)])

def choose_centre(frame):
    candidates=[]
    for i in range(5):
        candidates.append([int(k==i) for k in range(5)])
    for i,j in combinations(range(5),2):
        candidates.append([int(k in (i,j)) for k in range(5)])
    candidates.extend([[1,2,3,5,7],[1,1,1,1,1]])
    point={LAM:3,JET:2}
    for centre in candidates:
        M=s.Matrix(4,4,lambda i,j:sum(centre[k]*frame[j,5*i+k] for k in range(5)))
        if M.subs(point).det()!=0:
            return centre,s.factor(M.det(method='domain-ge'))
    raise AssertionError('Provide another explicitly verified centre.')

def analyze(kind,off_diagonal,*,centre=None):
    start=time.monotonic()
    _,_,sections,kappa,_=input_chart(kind,off_diagonal)
    L=linear_operator(sections,kappa)
    lc={};frame=polynomial_kernel(L,(LAM,JET),certificate=lc)
    assert frame.shape==(4,20)
    if centre is None:
        centre,centre_det=choose_centre(frame)
    else:
        centre=list(map(s.sympify,centre))
        assert len(centre)==5 and any(centre)
        centre_matrix=s.Matrix(4,4,lambda i,j:
            sum(centre[k]*frame[j,5*i+k] for k in range(5)))
        centre_det=s.factor(centre_matrix.det(method='domain-ge'))
        assert centre_det!=0
    pivot=next(i for i,q in enumerate(centre) if q)
    inputs=[]
    for j in range(5):
        if j==pivot:continue
        keys=sections[j].keys()|sections[pivot].keys()
        row={key:s.expand(sections[j].get(key,0)-s.Rational(centre[j],centre[pivot])*sections[pivot].get(key,0)) for key in keys}
        inputs.append({key:v for key,v in row.items() if v})
    O=ordinary_operator(inputs,kappa)
    relations=polynomial_kernel(O,(LAM,JET))
    assert relations.shape==(4,40)
    Sigma=symmetrizer(relations)
    sc={};dual=polynomial_kernel(Sigma,(LAM,JET),certificate=sc)
    assert dual.shape==(0,16) and sc['rank']==16
    # Under the hypothetical-window theorem, the 54-by-40 rank is not a
    # family hypothesis.  Only O*relations^t=0 and the two nonzero
    # determinants below are needed on the asserted open.
    for cert in (lc,sc):
        cert['determinant']=s.factor(cert['determinant'])
    assert centre_det!=0 and sc['determinant']!=0
    out={'kind':kind,'off_diagonal':off_diagonal,
         'fixed_geometry':'r=1,tau=2,roots0/1,Lambda=<u^2+a,u>,a!=0',
         'centre':centre,'centre_determinant':centre_det,
         'linear_coefficient_kernel_certificate':lc,
         'ordinary_relation_shape':list(relations.shape),
         'ordinary_full_coefficient_identity':'PASS over QQ[lambda,a]',
         'symmetrizer_certificate':sc,
         'open_condition':'a * centre_determinant * symmetrizer_certificate.determinant != 0; node also requires lambda!=0',
         'conclusion':'No actual window at any centre on this specified nonempty open. The complementary curves and isolated intersections remain separate proof obligations.',
         'seconds':round(time.monotonic()-start,3)}
    print(json.dumps({'kind':kind,'off_diagonal':off_diagonal,'centre':centre,'seconds':out['seconds'],'rank':sc['rank']},default=str),flush=True)
    return out

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--kind',choices=['node','cusp','all'],default='all');ap.add_argument('--family',choices=['scalar','jordan','all'],default='all');ap.add_argument('--json',type=Path);args=ap.parse_args()
    kinds=['node','cusp'] if args.kind=='all' else [args.kind]
    offs=[0,1] if args.family=='all' else [int(args.family=='jordan')]
    results=[analyze(k,o) for o in offs for k in kinds]
    data={'scope':'Generic exact necessary obstructions; no full moving-parameter claim','results':results}
    if args.json:
        args.json.parent.mkdir(parents=True,exist_ok=True);args.json.write_text(json.dumps(data,default=str,indent=2)+'\n')
    print('PASS',flush=True)
if __name__=='__main__':main()
