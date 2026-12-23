"""Recover a four-step successor by homogeneous normal forms over a point field.

The coefficient field is QQ or QQ[b]/q for a monic irreducible q.  All
input matrices sent to Singular are built from exact rational numbers.
"""
from __future__ import annotations

from itertools import islice, product
import shutil
import subprocess

from flint import fmpq, fmpq_poly, nmod_poly
from sympy import nextprime

from edge_field import I, J, ONE, ZERO, Linear, sparse
from edge_transport import Outside, _small_rational
from finite_completion import residue_value


def require(ok, message):
    if not ok:
        raise Outside(message)


def _transport_maps(rows, second, field):
    """Compressed multiplication tables U, B and the first Hom differential."""
    r = [[fmpq(str(x)) for x in row] for row in rows.tolist()]
    b = [[sum((second[j]*row[4*i+j] for j in I), ZERO) for row in r] for i in I]
    d2 = field.kernel(b, 6)
    require(len(d2) == 3, 'second evaluation')
    v = [[sum((x*row[k] for x, row in zip(a, r)), ZERO) for k in range(16)] for a in d2]
    u = field.kernel([[v[a][4*i+j] for a, i in product(J, I)] for j in I], 12)
    require(len(u) == 9, 'left contraction')

    def relations():
        for a, row in product(J, r):
            yield sparse([sum((h[4*a+i]*row[4*i+j] for i in I), ZERO)
                          for h in u for j in I])

    words, image = field.quotient(relations(), 36)
    require(len(words) == 19, 'degree-three quotient')
    # action[t] has the 76 coefficients of multiplication by the t-th basis element of U.
    action = [[image[4*t+j].get(k, ZERO) for j in I for k in range(19)] for t in range(9)]
    pivots = field.echelon(map(sparse, action))
    require(len(pivots) == 9, 'multiplication rank')
    free = [i for i in range(76) if i not in pivots]
    # Each point coordinate supplies nine of the 36 rows of delta transpose.
    delta = [[sum((a[19*j+k]*row[4*i+j] for j in I), ZERO) for row in r for k in range(19)]
             for i in I for a in action]
    kernel = field.kernel(delta, 114)
    require(len(kernel) == 81, 'first syzygies')
    return r, free, delta, kernel


def _coefficient(x):
    if x.degree() <= 0:
        return str(x[0])
    return '+'.join(f'({c})*b^{i}' for i, c in enumerate(x) if c)


def _matrix(render, name, n, m, entries):
    lines = [f'matrix {name}[{n}][{m}];']
    for i, j, vector in entries:
        terms = ['('+render(c)+')*'+x for c, x in zip(vector, 'xyzh', strict=True) if c]
        if terms:
            lines.append(f'{name}[{i+1},{j+1}]='+'+'.join(terms)+';')
    return '\n'.join(lines)


def _matrices(r, free, delta, kernel, render=_coefficient):
    ev = [[tuple(fmpq_poly(row[4*i+j]) for i in I) for row in r] for j in I]
    yield _matrix(render, 'ev', 4, 6, ((j, s, ev[j][s]) for j in I for s in range(6)))
    yield _matrix(render, 'contraction', 9, 114, (
        (a, k, [delta[9*i+a][k] for i in I]) for a in range(9) for k in range(114)))

    def projection():
        for h, pos in enumerate(free):
            j, k = divmod(pos, 19)
            for s in range(6):
                yield h, 19*s+k, ev[j][s]

    def pencil():
        for h, pos in enumerate(free):
            j, k = divmod(pos, 19)
            for t, row in enumerate(kernel):
                yield h, t, [sum((row[19*s+k]*r[s][4*i+j] for s in range(6)), ZERO) for i in I]

    yield _matrix(render, 'pr', 67, 114, projection())
    yield _matrix(render, 'lin', 67, 81, pencil())


def _program(field, matrices, prime=0):
    if prime or field.degree == 1:
        ring = f'ring r={prime},(x,y,z,h),(dp,C);'
        emit = 'print("coord "+string(c));'
    else:
        ring = 'ring r=(0,b),(x,y,z,h),(dp,C);\nminpoly='+_coefficient(field.q)+';'
        # Constant term of a reduced field representative, then divide by b.
        emit = f"""
        for(t=1;t<={field.degree};t++){{
          val=leadcoef(subst(poly(c),b,0));
          print("coord "+string(val));
          c=(c-val)/b;
        }}
        if(c!=0){{"COEFFICIENT";quit;}}
        """
    return '\n'.join([ring, *matrices, _BODY.replace('OUTPUT', emit)])


# The Hilbert functions of the two cokernels have denominator (1-t)^4.
# Their difference after weighting the second by 19 must eventually be one.
_BODY = """
ideal jj=minor(ev,4);
module rel=jj*freemodule(67),lin;
module gb=std(rel);
bigintvec h1=hilb(gb,1);
bigintvec h2=hilb(std(module(ev)),1);
int nmax=size(h1);
if(size(h2)>nmax){nmax=size(h2);}
bigint ca=0;
bigint cb=0;
bigint cc=0;
bigint cd=0;
int n;
for(n=0;n<=nmax+3;n++){
  if(n<size(h1)){ca=ca+h1[n+1];}
  if(n<size(h2)){ca=ca-19*h2[n+1];}
  cb=cb+ca;
  cc=cc+cb;
  cd=cd+cc;
  if(n>=3 && cd<1){"EMPTY";quit;}
  if(n>=4 && cd==1){break;}
}
if(n>nmax+3){"HIGH";quit;}
print("layer "+string(n));
matrix gens=pr*matrix(syz(contraction));
module sm=simplify(reduce(module(gens),gb),2);
int i,k,l,t;
vector g;
vector u;
vector w;
number c,val;
for(k=1;k<=ncols(sm);k++){
  if(deg(sm[k])>=n){k++;continue;}
  for(i=1;i<=4;i++){
    g=reduce(var(i)^(n-1-deg(sm[k]))*sm[k],gb);
    if(g==0){i++;continue;}
    u=reduce(var(i)*g,gb);
    if(u==0){i++;continue;}
    for(l=1;l<=4;l++){
      w=reduce(var(l)*g,gb);
      if(w==0){c=0;}
      else{c=leadcoef(w)/leadcoef(u);}
      if((w-c*u)!=0){"RANK";quit;}
      OUTPUT
    }
    "FOUND";quit;
  }
}
"MISSING";quit;
"""


def _invoke(field, maps, prime=0, root=0):
    binary = shutil.which('Singular')
    if not binary:
        raise RuntimeError('Add Singular to PATH for homogeneous transport')
    def render(c):
        return str(residue_value(c, prime, root)) if prime else _coefficient(c)

    program = _program(field, _matrices(*maps, render=render), prime)
    proc = subprocess.run([binary, '-q'], input=program,
                          text=True, capture_output=True)
    lines = [s.strip() for s in proc.stdout.splitlines() if s.strip()]
    if (proc.returncode or not lines or proc.stderr.strip() or any(s.startswith('?') for s in lines)
            or lines[-1] not in ('EMPTY', 'HIGH', 'MISSING', 'RANK', 'FOUND')):
        raise RuntimeError('Singular failed: '+(proc.stderr+proc.stdout)[:600])
    require(lines[-1] == 'FOUND', 'invalid graded transport: '+lines[-1])
    layers = [int(s[6:]) for s in lines if s.startswith('layer ')]
    values = [fmpq(s[6:]) for s in lines if s.startswith('coord ')]
    d = 1 if prime else field.degree
    if len(layers) != 1 or len(values) != 4*d:
        raise RuntimeError('Incomplete homogeneous transport output')
    first = [fmpq_poly(values[d*i:d*(i+1)]) for i in I]
    require(any(first), 'zero first point')
    return first, layers[0]

def successor(rows, second, field):
    """Exact homogeneous normal forms in the given point field."""
    return _invoke(field, _transport_maps(rows, second, field))


def _split_primes(q, attempts):
    p = 1000000021
    for _ in range(attempts):
        if int(q.denom()) % p:
            f = nmod_poly(q.numer().coeffs(), p)
            roots = sorted(int(x) for x, e in f.roots() if e == 1)
            if len(roots) == q.degree():
                yield p, roots
        p = int(nextprime(p))


def _interpolate(field, maps, prime, roots):
    # The normalization must be the same for all conjugates.
    a = [nmod_poly([], prime) for _ in I]
    pivot = None
    layers = []
    z = nmod_poly([0, 1], prime)
    f = nmod_poly(field.q.numer().coeffs(), prime)
    for root in roots:
        v, n = _invoke(field, maps, prime, root)
        layers.append(n)
        v = [residue_value(x, prime, 0) for x in v]
        i = next(k for k in I if v[k])
        if pivot is not None and i != pivot:
            raise Outside('inconsistent charts')
        pivot = i
        g = f//(z-root)
        unit = pow(int(g(root))*v[i], -1, prime)
        for k in I:
            a[k] += g*((unit*v[k]) % prime)
    return pivot, [int(c[j]) for c in a for j in range(field.degree)], layers


def trials(rows, second, field):
    """Lift candidates only. Every candidate must pass the exact two-mark test."""
    maps = _transport_maps(rows, second, field)
    d = field.degree
    m, accum = 1, [0]*(4*d)
    pivot, primes, degrees = None, [], []
    for p, roots in islice(_split_primes(field.q, 96), 2):
        try:
            i, values, layers = _interpolate(field, maps, p, roots)
        except (Outside, ZeroDivisionError, RuntimeError, ValueError):
            continue
        if pivot is not None and i != pivot:
            continue
        pivot = i
        u = pow(m, -1, p)
        accum = [a+m*(((b-a)*u) % p) for a, b in zip(accum, values)]
        m *= p
        primes.append(p)
        degrees.append(layers)
        try:
            coeffs = [fmpq(str(_small_rational(a, m))) for a in accum]
        except ValueError:
            pass
        else:
            v = [fmpq_poly(coeffs[d*j:d*(j+1)]) for j in I]
            yield v, dict(primes=list(primes), layers=list(degrees))
