"""Recover the four-step successor of any marked rational point and an AS completion.

Input over QQ: six relation rows of length sixteen (entry 4*i+j for ij) and
a nonzero row 'second' giving the second projection of a point pair Q.
No fixed point or AS assumption. Singular computes module normal forms on
affine charts of the first projection. The final AS check is independent.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
from math import isqrt
from pathlib import Path
import shutil
import subprocess

import sympy as sp
from sympy import Matrix, eye, kronecker_product as kron

from finite_rank_recognition import finite_edge_by_minors, rank_three_everywhere, sparse
from marked_edge_completion import recover


class Outside(ValueError):
    """Failed a necessary condition for geometric AS completion."""


def _check(ok, condition):
    if not ok:
        raise Outside(condition)


def _quotient(m):
    """Rows for a cokernel projection."""
    return m.T.to_DM().to_field().nullspace().to_Matrix()


def _validate(rows, second):
    if (rows.shape != (6, 16) or second.shape != (1, 4)
            or any(x.is_Rational is not True for x in (*rows, *second))
            or rows.rank() != 6 or second.is_zero_matrix):
        raise ValueError('Expected an independent rational six-plane and a projective point')
    if (kron(eye(4), second)*rows.T).rank() == 4:
        raise ValueError('The given point does not lie in the second projection')


@dataclass
class Transport:
    # ev_i: R -> V_2.  lin_i: F -> J,  free: complement to the image of U.
    ev: tuple
    lin: tuple
    action: Matrix
    free: list

    def at(self, first):
        return sum((a*x for a, x in zip(self.lin, first)), sp.zeros(81, 67))


def pencil(rows, second):
    """Build the 81 by 67 linear pencil for Q, with 19 known kernel directions on X."""
    _validate(rows, second)
    rel = [sparse(r) for r in rows.tolist()]
    _check(all(rank_three_everywhere(rel, rev) for rev in (False, True)), 'evaluation rank')
    r = rows.T
    eq = kron(eye(4), second)*r
    d2 = r*_quotient(eq.T).T
    v = Matrix(12, 4, lambda i, j: d2[4*(i % 4)+j, i//4])
    u = _quotient(v)
    _check(u.rows == 9, 'left contraction rank')
    s = kron(u, eye(4))*kron(eye(3), r)
    b = _quotient(s)
    _check(b.rows == 19, 'degree-three quotient')
    # Hom(V_2,B) is flattened by argument, with the output varying fastest.
    action = Matrix(76, 9, lambda i, j: b[i % 19, 4*j+i//19])
    pivots = action.T.to_DM().rref()[1]
    _check(len(pivots) == 9, 'multiplication rank')
    free = [i for i in range(76) if i not in pivots]
    ev = tuple(r[4*i:4*i+4, :] for i in range(4))
    maps = [kron(e.T, eye(19)) for e in ev]
    delta = Matrix.hstack(*(m*action for m in maps))
    j = _quotient(delta)
    _check(j.rows == 81, 'first syzygies')
    lin = tuple((j*m)[:, free] for m in maps)
    return Transport(ev, lin, action, free)


def _matrix(name, matrices, variables, prime=0):
    # Only exact rational entries and the four fixed chart symbols reach Singular.
    text = [f'matrix {name}[{matrices[0].rows}][{matrices[0].cols}];']
    entries = {}
    for a, m in zip(variables, matrices):
        for key, x in m.todok().items():
            if x.is_Rational is not True:
                raise ValueError('Non-rational matrix entry')
            if prime:
                x = (int(x.p)*pow(int(x.q), -1, prime)) % prime
            entries.setdefault(key, []).append('('+str(x)+')*'+a)
    for (i, j), terms in sorted(entries.items()):
        text.append(f'{name}[{i+1},{j+1}]='+'+'.join(terms)+';')
    return '\n'.join(text)


def program(data, pivot, prime=0):
    """Three variables, no minors of the large matrix."""
    if type(prime) is not int or prime not in (0, 65521):
        raise ValueError('Unsupported coefficient field')
    if pivot not in range(4):
        raise ValueError('Invalid affine chart')
    v = ['x', 'y', 'z']
    v.insert(pivot, '1')
    dual = [kron(e, eye(19)) for e in data.ev]
    return '\n'.join([
        f'ring r={prime},(x,y,z),(dp,C);',
        _matrix('ev', data.ev, v, prime),
        _matrix('lin', [m.T for m in data.lin], v, prime),
        _matrix('contraction', [data.action.T*m for m in dual], v, prime),
        _matrix('pr', [m[data.free, :] for m in dual], v, prime),
        '''
ideal ii=std(minor(ev,4));
module rel=ii*freemodule(67),lin;
module gb=std(rel);
matrix gens=pr*matrix(syz(contraction));
module sm=simplify(reduce(module(gens),gb),2);
if(size(sm)==0){"EMPTY";quit;}
vector h=sm[1];
vector q;
number c;
int i;
for(i=1;i<=ncols(sm);i++){
  q=sm[i];
  c=leadcoef(q)/leadcoef(h);
  if((q-c*h)!=0){"RANK";quit;}
}
for(i=1;i<=3;i++){
  q=reduce(var(i)*h,gb);
  if(q==0){c=0;}
  else{c=leadcoef(q)/leadcoef(h);}
  if((q-c*h)!=0){"MULT";quit;}
  print("coord "+string(c));
}
"FOUND";quit;
'''])


def chart(data, pivot, prime=0):
    binary = shutil.which('Singular')
    if not binary:
        raise RuntimeError('Add Singular to PATH to compute the transport module')
    proc = subprocess.run([binary, '-q'], input=program(data, pivot, prime),
                          text=True, capture_output=True)
    lines = [t.strip() for t in proc.stdout.splitlines() if t.strip()]
    if (proc.returncode or not lines or proc.stderr.strip() or any(t.startswith('?') for t in lines)
            or lines[-1] not in ('EMPTY', 'RANK', 'MULT', 'FOUND')):
        raise RuntimeError('Singular failed: '+(proc.stderr+proc.stdout)[:600])
    if lines[-1] == 'EMPTY':
        return None
    _check(lines[-1] == 'FOUND', 'the transport module does not have length one')
    coords = [sp.Rational(t[6:]) for t in lines if t.startswith('coord ')]
    if len(coords) != 3:
        raise RuntimeError('Incomplete chart output')
    coords.insert(pivot, sp.Integer(1))
    return Matrix([coords])


def _small_rational(x, prime):
    """Try a small rational lift. Only QQ verification can certify a candidate."""
    a, b = prime, int(x) % prime
    u, v = 0, 1
    bound = isqrt(prime//2)
    while b > bound:
        t = a//b
        a, b = b, a-t*b
        u, v = v, u-t*v
    if not v or abs(v) > bound:
        raise ValueError('No small rational lift')
    return sp.Rational(b, v)


def _candidate(data, second, rows):
    # First try the first projection of Q itself, which often works.
    first = _quotient(kron(eye(4), second)*rows.T)
    if data.at(first).to_DM().rank() == 47:
        return first
    _check(not finite_edge_by_minors([sparse(row) for row in rows.tolist()]),
           'non-fixed mark on a finite edge')
    # Unlucky reductions and failed lifts carry no negative information.
    for i in range(4):
        try:
            trial = chart(data, i, 65521)
            if trial is None:
                continue
            first = trial.applyfunc(lambda x: _small_rational(x, 65521))
        except (ValueError, RuntimeError):
            continue
        if ((kron(first, eye(4))*rows.T).rank() == 3
                and data.at(first).to_DM().rank() == 47):
            return first
    for i in range(4):
        first = chart(data, i)
        if first is not None:
            _check((kron(first, eye(4))*rows.T).rank() == 3, 'successor evaluation')
            _check(data.at(first).to_DM().rank() == 47, 'pencil rank')
            return first
    raise Outside('no successor on any affine chart')


def transport(rows, second):
    """Return the forward first coordinate and the 01|23 top with input at 12."""
    data = pencil(rows, second)
    first = _candidate(data, second, rows)
    w = recover(rows, first, second_point=second)
    _check(w is not None, 'two-point reconstruction or all-degree AS test')
    return first/next(x for x in first if x), w


def load(path):
    obj = json.loads(Path(path).read_text())

    def row(v):
        if not isinstance(v, list) or not all(type(x) in (int, str) for x in v):
            raise ValueError('Use integers and rational strings')
        return [sp.Rational(x) for x in v]

    return Matrix([row(v) for v in obj['rows']]), Matrix([row(obj['second'])])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('file', type=Path)
    p.add_argument('--window', action='store_true')
    args = p.parse_args()
    try:
        rows, second = load(args.file)
        first, w = transport(rows, second)
    except Outside as exc:
        answer = dict(geometric_as=False, failure=str(exc))
    except (ValueError, TypeError, KeyError, OSError, RuntimeError) as exc:
        p.error(str(exc))
    else:
        answer = dict(geometric_as=True, successor_first=list(map(str, first)))
        if args.window:
            answer['tensor'] = list(map(str, w))
    print(json.dumps(answer))


if __name__ == '__main__':
    main()
