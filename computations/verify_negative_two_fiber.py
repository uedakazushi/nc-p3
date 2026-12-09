#!/usr/bin/env python3
"""Reproduce one finite-field fiber of the public negative-two frame.

Requires Singular (tested 4.4.1), SymPy and python-flint. All coefficient
fields are F_97 or explicitly irreducible finite extensions. This checks
only a specified finite fiber and degrees <=5; it proves neither AS
regularity nor characteristic-zero or geometric component counts.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import re
import subprocess
import tempfile

from flint import nmod_poly
import sympy as sp
from verify_negative_two_frame import build, export_diagnostic_fiber


FIXED = {32:46, 4:4, 7:55, 11:9, 28:51, 9:51,
         0:1, 8:4, 13:7, 18:10, 20:13, 30:16,
         33:19, 34:22, 35:25, 36:28}


def run_singular(binary, path, timeout):
    result = subprocess.run([binary, '-q', str(path)], capture_output=True,
                            text=True, timeout=timeout, check=True)
    if re.search(r'^\s*\?', result.stdout, re.M):
        raise RuntimeError(result.stdout)
    return result.stdout


def certificate(binary, timeout):
    data, _ = build()
    z = sp.symbols('z:38')
    a = sp.Symbol('a')
    words = list(product(range(4), repeat=4))
    ix = {q:j for j,q in enumerate(words)}
    exchange = (1,0,3,2)
    pairs = [(q,q[2:]+q[:2]) for q in words if q<q[2:]+q[:2]
             and q[0]!=q[1] and q[2]!=q[3]
             and q[2]!=exchange[q[1]] and q[0]!=exchange[q[3]]]
    assert len(pairs)==38
    jacobian = sp.Matrix(list(map(sp.sympify,data['equations']))).jacobian(z)
    body = Path(__file__).with_name('negative_two_fiber_center.sing').read_text()
    results = []
    with tempfile.TemporaryDirectory(prefix='nc-p3-frame-fiber-') as directory:
        directory = Path(directory)
        source, lex = directory/'fiber.sing', directory/'lex.txt'
        export_diagnostic_fiber(data, source)
        source.write_text(source.read_text().replace('quit;', f'write("{lex}",H);quit;'))
        log = run_singular(binary, source, timeout)
        assert 'dimension, length\n0\n37\n' in log and 'lex basis size\n22\n' in log
        h = [sp.sympify(f.replace('^','**')) for f in lex.read_text().strip().split(',')]
        poly = sp.Poly(h[0],z[37])
        factors = nmod_poly([int(poly.nth(j))%97 for j in range(poly.degree()+1)],97).factor()[1]
        assert sorted(f.degree() for f,m in factors)==[1,1,2,33]
        assert all(m==1 for f,m in factors)
        values = {j:sp.Integer(v) for j,v in FIXED.items()}
        values[37] = a
        for equation in h[1:]:
            variables = list(equation.free_symbols-{z[37]})
            assert len(variables)==1
            variable = variables[0]
            poly = sp.Poly(equation,variable)
            assert poly.degree()==1 and poly.nth(1)==1
            values[z.index(variable)] = -poly.nth(0).subs(z[37],a)
        assert len(values)==38
        for factor, multiplicity in factors:
            def residue(value):
                if value==0:
                    return nmod_poly([],97)
                poly=sp.Poly(value,a)
                return nmod_poly([int(poly.nth(j))%97 for j in range(poly.degree()+1)],97)%factor
            def fmt(value):
                return str(value).replace('x','a')
            coefficients=[residue(values[j]) for j in range(38)]
            tensor=[nmod_poly([],97) for _ in words]
            for value,(q,r) in zip(coefficients,pairs):
                tensor[ix[q]],tensor[ix[r]]=value,-value
            code=['ring R=(97,a),(t),dp;', 'minpoly='+fmt(factor)+';',
                  'LIB "matrix.lib";',
                  'proc rk(matrix A){module N=A;N=std(N);return(size(N));}']
            for j,axes in enumerate(((0,1,2,3),(1,2,3,0),(0,2,1,3))):
                entries=[tensor[ix[tuple(q[axes.index(k)] for k in range(4))]] for q in words]
                code.append(f'matrix M{j}[16][16]='+','.join(map(fmt,entries))+';')
                code.append(f'print("cut {j} rank");print(rk(M{j}));')
            for j in range(2):
                code.append(f'module R{j}=transpose(M{j});R{j}=std(R{j});matrix Q{j}=transpose(matrix(R{j}));')
            def evaluate(expression):
                total=nmod_poly([],97)
                for powers,coefficient in sp.Poly(expression,*z).terms():
                    term=nmod_poly([int(coefficient)%97],97)
                    for j,power in enumerate(powers):
                        if power:
                            term=term*pow(coefficients[j],power)%factor
                    total+=term
                return fmt(total%factor)
            code.append('matrix J[30][38]='+','.join(evaluate(e) for e in jacobian)+';')
            code.append('print("frame Jacobian rank");print(rk(J));')
            for c in range(4):
                entries=[tensor[ix[c,b,k,d]] for k in range(4) for b,d in product(range(4),repeat=2)]
                code.append(f'matrix U{c}[4][16]='+','.join(map(fmt,entries))+';')
                code.append(f'print("middle support {c}");print(rk(U{c}));')
            source.write_text('\n'.join(code)+'\n'+body)
            log=run_singular(binary,source,timeout)
            def number(tag):
                match=re.search(re.escape(tag)+r'\n(\d+)\n',log)
                assert match is not None, log
                return int(match.group(1))
            paths=[tuple(map(int,t)) for t in re.findall(r'path dimension\n(\d+)\n(\d+)\n(\d+)\n',log)]
            assert paths==[(d,p,int(sp.binomial(d+3,3))) for d in range(1,6) for p in range(2)]
            centers=[tuple(map(int,t)) for t in re.findall(r'center character and dimension\n(-?\d+)\n(\d+)\n',log)]
            assert len(centers)==2 and centers[0][0]==1 and centers[1][0]==-1
            special = factor.degree()==1 and int(factor[0])==0
            assert centers==[(1,4),(-1,2 if special else 1)]
            ranks=[number(f'cut {j} rank') for j in range(3)]
            assert ranks==[6,6,9 if special else 12]
            assert number('frame Jacobian rank')==22
            middle=[number(f'middle support {c}') for c in range(4)]
            assert middle==([4,4,3,3] if special else [4,4,4,4])
            results.append({'extension_degree':factor.degree(),
                            'defining_irreducible_polynomial':fmt(factor),
                            'adjacent_ranks':ranks[:2], 'opposite_rank':ranks[2],
                            'frame_tangent_dimension':16, 'marked_middle_supports':middle,
                            'path_dimensions_through_five':[4,10,20,35,56],
                            'quartic_center_characters':centers})
    return {'prime':97,'fiber_length':37,'squarefree':True,'factors':results,
            'scope':'One specified finite-field fiber only. No all-degree AS, '
                    'characteristic-zero lifting or component count.'}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--singular',default='Singular')
    parser.add_argument('--timeout',type=int,default=180)
    args=parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(args.singular,args.timeout)},indent=2))
