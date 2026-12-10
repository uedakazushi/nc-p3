#!/usr/bin/env python3
"""An exact rational component of the theta=5 linear rank-drop locus.

The three determinant checks require Singular on PATH. They run in temporary
files in parallel; no expanded minors or external source coefficients are stored.
This is a linear-kernel locus, NOT the completed rank-six or AS locus.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import sympy as s

from verify_external_four_fixed_completion import universal_cross_space


def model():
    variables = s.symbols('a b c d e f A B C D E F')
    a, b, c, d, e, f, aa, bb, cc, dd, ee, ff = variables
    left = s.Matrix([[a, b, c], [b, d, e], [c, e, f]])
    right = s.Matrix([[aa, bb, cc], [bb, dd, ee], [cc, ee, ff]])
    q = s.diag(left, right)
    k = s.Matrix([[0, 0, 0, 1, 0, -1], [0, -5, 0, 0, 1, 0],
                  [5, 0, -1, 0, 0, 0], [0, 0, 0, -1, 0, 1],
                  [0, 1, 0, 0, -5, 0], [-1, 0, 5, 0, 0, 0]])
    cross, _ = universal_cross_space()
    pairs = [(i, j) for i in range(6) for j in range(i, 6)]
    linear = s.Matrix.hstack(*(s.Matrix([(k.T*q*z+z.T*q*k)[i, j]
                                        for i, j in pairs]) for z in cross))
    sl, tr = left.adjugate(), right.adjugate()
    h = s.expand(sl[0, 2]*tr[0, 2]*(5*(f*aa+a*ff)-26*c*cc)
                 - sl[0, 1]*tr[0, 1]*(5*(d*aa+a*dd)-26*b*bb))
    g = s.expand(f*(-sl[1, 2]*tr[0, 2]+sl[2, 2]*tr[0, 1])
                 + ff*(a*(sl[0, 0]*bb+5*sl[0, 1]*dd+5*sl[0, 2]*ee)
                       - 5*b*(sl[0, 0]*aa+5*sl[0, 1]*bb+5*sl[0, 2]*cc)))
    return variables, left, right, linear, h, g


def determinant_check(job):
    executable, variables, matrix, h, expected = job
    def code(value):
        return str(s.expand(value)).replace('**', '^')
    source = ('ring r=0,('+','.join(map(str, variables))+'),dp;\n'
              'matrix m[18][18]='+','.join(code(v) for v in matrix)+';\n'
              'poly h='+code(h)+';\npoly p=det(m);\n')
    if expected is None:
        source += 'ideal hh=std(ideal(h));\npoly check=reduce(p,hh);\n'
    else:
        source += 'poly check=p-('+code(expected)+');\n'
    source += ('if(check==0){print("CERTIFICATE_PASS");}'
               'else{print("CERTIFICATE_FAIL");}\nquit;\n')
    with tempfile.TemporaryDirectory(prefix='nc-p3-linear-minor-') as directory:
        path = Path(directory)/'check.sing'
        path.write_text(source)
        result = subprocess.run([executable, '-q', str(path)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert 'CERTIFICATE_PASS' in result.stdout and 'CERTIFICATE_FAIL' not in result.stdout
    assert '? error' not in result.stdout, result.stdout
    return 'PASS'


def certificate(executable):
    variables, left, right, linear, h, g = model()
    a, b, c, d, e, f, aa, bb, cc, dd, ee, ff = variables
    assert s.Poly(h, *variables).total_degree() == 6
    assert s.degree(h, aa) == 1
    h1, h0 = s.diff(h, aa), h.subs(aa, 0)
    assert s.gcd(h1, h0) == 1
    assert linear[15, :]+2*linear[17, :]+linear[20, :] == s.zeros(1, 18)
    sample = dict(zip(variables, [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]))
    assert linear.subs(sample).rank() == 18
    sample[aa] = s.cancel(-h0.subs(sample)/h1.subs(sample))
    assert sample[aa] == s.Rational(10900, 227)
    assert h.subs(sample) == 0
    assert left.det().subs(sample) and right.det().subs(sample)
    assert linear.subs(sample).rank() == linear[:17, :].subs(sample).rank() == 17
    assert linear[:17, :17].subs(sample).det() != 0
    # Reproduce only three full minors: the fourth remaining row is dependent.
    expected = -26542080*left.det()*right.det()*ff*g*h
    jobs = [(executable, variables, linear.extract(list(range(17))+[row], range(18)),
             h, expected if row == 17 else None) for row in [17, 18, 19]]
    with ThreadPoolExecutor(max_workers=3) as pool:
        checks = list(pool.map(determinant_check, jobs))
    # Both selected anchors lie in H. The public P base curve has G nonzero
    # generically, certified at its established good reduction modulo97.
    x, di, fi = s.symbols('x di fi')
    upper = (40*di*fi*x+26*(81*di+fi))/(5*(9*di+fi))
    sub = dict(zip(variables, [x, 1, 3, 1, 0, -1, upper, 1, -3, di, 0, fi]))
    assert s.cancel(h.subs(sub, simultaneous=True)) == 0
    val = s.cancel(g.subs(sub, simultaneous=True).subs({x: 1, di: 39, fi: 20}))
    assert int(s.numer(val))*pow(int(s.denom(val)), -1, 97) % 97 == 1
    diagonal = dict(zip(variables, [1, 0, 0, 1, 0, -1, 1, 0, 0, -1, 0, 1]))
    assert h.subs(diagonal) == 0
    return {'status': 'PASS', 'coefficient_field': 'Q', 'fixed_theta': 5,
            'hypersurface_degree': 6, 'linear_in_A': True,
            'primitive_linear_coefficients_gcd': 1,
            'generic_linear_rank': 17, 'ambient_generic_linear_rank': 18,
            'three_exact_determinant_checks': checks,
            'sample_A': str(sample[aa]), 'public_P_curve_G_mod97': 1,
            'scope': 'H is a geometrically integral rational component of rank(L)<=17. '
                     'On det(S)*det(T)*F*G !=0 the rank-drop condition is H=0. '
                     'No classification of its quadratic completions or AS locus.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--singular', default=shutil.which('Singular'))
    args = parser.parse_args()
    assert args.singular, 'Singular must be on PATH, or pass --singular /path/to/Singular'
    print(json.dumps(certificate(args.singular), indent=2))
