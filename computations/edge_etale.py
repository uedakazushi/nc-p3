"""All maps in a finite edge isomorphism scheme over QQ.

Remove the scalar fourth roots of unity in the graded quotient by the two
determinant-one equations. Only three homogeneous summands are needed.
"""
from __future__ import annotations

from itertools import combinations
from math import comb
import shutil
import subprocess

from flint import fmpq, fmpq_mat, fmpq_poly
from sympy import Matrix, Rational

from edge_corner import _binary_equations, _map, constraints, dense
from edge_spectrum import Maps, Z, _c, _poly
from homogeneous_transport import _coefficient


def _symmetrizers(rows):
    """All A such that (A tensor 1) R consists of symmetric matrices."""
    data = [list(map(_c, dense(r))) for r in rows]
    system = [[(r[4*u+j] if a == i else -r[4*u+i] if a == j else 0)
               for a in range(4) for u in range(4)]
              for r in data for i, j in combinations(range(4), 2)]
    return [x.reshape(4, 4) for x in Matrix(system).nullspace()]


def _forced(source, target, left):
    """When symmetry identifies the two spaces, h is forced up to scalar."""
    a, b = map(_symmetrizers, (source, target))
    if len(a) != len(b):
        return []
    if len(a) != 1:
        return None
    if not a[0].det():
        return None if not b[0].det() else []
    if not b[0].det():
        return []
    c = a[0].inv()
    return [[fmpq_poly(fmpq(int(t.p), int(t.q))) for t in b[0]*Matrix(4, 4, list(map(_c, g)))*c]
            for g in left]


# Multiply weight-zero monomials by x_i, y_j and optionally the point parameter.
# Read off the standard monomials of weight (1,0) and (0,1) from the reductions.
_REDUCE = """
option(redSB);
option(redTail);
ideal gb=std(a);
if (reduce(poly(1),gb)==0) { "EMPTY"; quit; }
if (dim(gb)!=0) { "INFINITE"; quit; }
ideal basis=kbase(gb);
int n=size(basis);
int i,j,l,k,u;
intvec ex;
poly f;
"START";
n;
for(i=1;i<=n;i++)
{
 ex=leadexp(basis[i]);
 l=0;
 for(k=1;k<=m;k++){ l=l+ex[k]; }
 u=0;
 for(k=m+1;k<=numxy;k++){ u=u+ex[k]; }
 if((l%4==0) and (u%4==0))
 {
  "B|"+string(basis[i]);
  for(j=1;j<=outputs;j++)
  {
   f=reduce(var(j)*basis[i],gb);
   while (f!=0)
   {
    "C|"+string(j)+"|"+string(leadcoef(f))+"|"+string(leadmonom(f));
    f=f-lead(f);
   }
  }
 }
}
"END";
quit;
"""


def _solve(field, forms, left, right, forced, *, with_parameter=False):
    binary = shutil.which('Singular')
    if not binary:
        raise RuntimeError('Add Singular to PATH to enumerate the finite edge maps')
    if with_parameter and field.degree < 2:
        raise ValueError('No auxiliary variable for rational edges')
    variables = f'x(1..{len(left)})'
    equations = list(_binary_equations(field, forms, left, right))
    if forced:
        equations = [x.replace('y(', 'x(') for x in equations]
    else:
        variables += f',y(1..{len(right)})'
        equations.append('det(h)-1')
    equations.append('det(g)-1')
    count = len(left)+(0 if forced else len(right))
    if field.degree > 1:
        # The extra coordinate runs through the embeddings of the completion
        # field and is homogeneous of weight zero for both scalar actions.
        variables += ',b'
        ordering = f'(dp({count}),dp(1))'
        equations.append(_coefficient(field.q))
    else:
        ordering = 'dp'
    program = [f'ring r=0,({variables}),{ordering};', _map('g', 'x', left)]
    if not forced:
        program.append(_map('h', 'y', right))
    program.extend(['ideal a='+','.join(equations)+';', f'int m={len(left)}; int numxy={count};',
                    f'int outputs={count+int(with_parameter)};', _REDUCE])
    p = subprocess.run([binary, '-q'], input='\n'.join(program), text=True, capture_output=True)
    lines = [s.strip() for s in p.stdout.splitlines() if s.strip()]
    if p.returncode or p.stderr.strip() or any(s.startswith('?') for s in lines):
        raise RuntimeError('Singular failed on edge maps: '+(p.stderr+p.stdout)[:500])
    if lines == ['EMPTY']:
        return None
    if len(lines) < 4 or lines[0] != 'START' or lines[-1] != 'END':
        raise ArithmeticError('Expected a finite edge isomorphism scheme: '+p.stdout[:200])
    return _matrices(lines[2:-1], int(lines[1]), len(left), 0 if forced else len(right),
                     with_parameter=with_parameter)


def _matrices(lines, length, m, n, *, with_parameter=False):
    """Images in each target summand span, as some linear combination is a unit."""
    d, residue = divmod(length, 16 if n else 4)
    if residue or not d:
        raise ArithmeticError('Wrong length for the free scalar action')
    basis, first, second, parameter = [], {}, {}, []
    images = [fmpq_mat(d, d) for _ in range(m+n)]
    for line in lines:
        fields = line.split('|')
        if fields[0] == 'B':
            basis.append(fields[1])
        elif fields[0] == 'C':
            _, j, c, mon = fields
            j = int(j)-1
            if with_parameter and j == m+n:
                parameter.append((mon, len(basis)-1, fmpq(c)))
                continue
            loc = first if j < m else second
            row = loc.setdefault(mon, len(loc))
            images[j][row, len(basis)-1] = fmpq(c)
        else:
            raise ValueError('Unexpected standard basis output')
    if len(set(basis)) != d or len(first) != d or (n and len(second) != d):
        raise ArithmeticError('Wrong size of a homogeneous summand')
    result = basis.index('1'), images[:m], images[m:]
    if not with_parameter:
        return result
    rows = {x: i for i, x in enumerate(basis)}
    matrix = fmpq_mat(d, d)
    for mon, j, c in parameter:
        matrix[rows[mon], j] = c
    return (*result, matrix)


def _combinations(maps, degree):
    """Some small coefficients, followed by interpolation with a degree bound."""
    def evaluate(values):
        return sum((a*x for a, x in zip(maps, values) if x), fmpq_mat(d, d))

    d = maps[0].nrows()
    for i in range(3):
        yield evaluate([((j*j+(i+1)*j+2) % (7+2*i))-3-i for j in range(len(maps))])
    for t in range(degree*(len(maps)-1)+1):
        yield evaluate([t**i for i in range(len(maps))])


def _unit(maps):
    """A linear combination nonvanishing at all geometric points."""
    d = maps[0].nrows()
    total = sum(maps, fmpq_mat(d, d))
    if total.det():
        return total
    for x in _combinations(maps, d):
        if x.det():
            return x
    raise ArithmeticError('No nonvanishing projective linear form')


def _row_polynomial(z, f, one):
    """A row of adj(TI-z) nonzero at each root, after a row combination."""
    d = z.nrows()
    for t in range(1, d*(d-1)+2):
        start = fmpq_mat([[t**i for i in range(d)]])
        v, rows = start, []
        for i in range(d-1, -1, -1):
            rows.append(v.entries())
            v = v*z+f[i]*start
        rows.reverse()
        denominator = fmpq_poly([row[one] for row in rows])
        if f.gcd(denominator).degree() == 0:
            return fmpq_mat(rows)
    raise ArithmeticError('Missing simultaneous evaluation row')


def _coordinates(one, x, y):
    """The first projective factor separates. The joint scale need not be one."""
    d = x[0].nrows()
    c = _unit(x)
    for a in _combinations(x, comb(d, 2)):
        z = c.solve(a)
        f = z.charpoly()
        if f.gcd(f.derivative()).degree() == 0:
            break
    else:
        raise ArithmeticError('No primitive element in the finite edge algebra')

    def evaluate(unit, maps):
        col = fmpq_mat([[a[i, one] for a in maps] for i in range(d)])
        return (row*unit.solve(col)).transpose()

    row = _row_polynomial(z, f, one)
    left = evaluate(c, x)
    return f, left, evaluate(_unit(y), y) if y else left


def _decode(values, bases):
    def expression(coeffs):
        return sum(Rational(int(x.numerator), int(x.denominator))*Z**i
                   for i, x in enumerate(coeffs) if x)

    f, left, right = values
    matrices = []
    for space, part in zip(bases, (left, right), strict=True):
        m = fmpq_mat([[x[0] for x in a] for a in space]).transpose()
        matrices.append(Matrix(4, 4, list(map(expression, (m*part).tolist()))))
    return Maps(_poly(expression(f.coeffs())), *matrices)


def finite_maps(source, target, field, left, right, *, symmetry=True):
    """All projective pairs for AS edges with finite stabilizers. Inputs over QQ."""
    if field.degree != 1:
        raise ValueError('Requires rational edges')
    if not left or not right:
        return Maps.empty()
    forced = _forced(source, target, left) if symmetry else None
    if forced == []:
        return Maps.empty()
    if forced is not None:
        right = forced
    result = _solve(field, constraints(source, target, field), left, right, forced is not None)
    if result is None:
        return Maps.empty()
    return _decode(_coordinates(*result), (left, right))
