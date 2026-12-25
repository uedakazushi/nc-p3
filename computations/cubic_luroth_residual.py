"""A degree-five unramified quotient of a hyperelliptic curve of genus eleven."""
from functools import cache
from itertools import combinations
from math import factorial
from pathlib import Path
import sys
import sympy as sp
from flint import nmod_mat, nmod_poly
from sympy.combinatorics import Permutation, PermutationGroup

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth import pencil, at
from cubic_polar_net import F

x, y = sp.symbols('x y')


@cache
def residual(f=F):
    a, b = [at(t, x) for t in pencil(f)]
    w = sp.Poly(a.diff(x)*b-b.diff(x)*a, x).primitive()[1]
    d = sp.Poly(sp.resultant(w.as_expr().subs(x, y), a*b.subs(x, y)-b*a.subs(x, y), y), x)
    z = d.exquo(w**2)
    return w, z.primitive()[1]


def reduction(p, f=F):
    return nmod_poly([int(c) for c in reversed(residual(f)[1].all_coeffs())], p)


def local_group(n):
    # Interchange blocks and take paired transpositions, including different
    # transpositions in a given block for two different partners.
    def perm(pairs):
        w = list(range(3*n))
        for a, b in pairs:
            w[a], w[b] = w[b], w[a]
        return Permutation(w)
    swaps = [perm([(3*i+j, 3*i+3+j) for j in range(3)]) for i in range(n-1)]
    double = [perm([(0, 1), (3, 4)]), perm([(1, 2), (6, 7)])]
    return PermutationGroup(swaps+double)


def splitting(n=8):
    # Even subsets modulo the full set; the first n-2 pairs generate the
    # block-constant part and two internal pairs per block its complement.
    rows = [[int(k//3 in (i, n-1)) for k in range(3*n)] for i in range(n-2)]
    rows += [[int(k in (3*i+j, 3*i+2)) for k in range(3*n)] for i in range(n) for j in range(2)]
    a = nmod_mat(rows, 2)
    gram = a*a.transpose()
    return gram.rank(), all(int(gram[i, j]) == 0 for i in range(n-2) for j in range(n-2, 3*n-2))


if __name__ == '__main__':
    w, z = residual()
    print('degrees and gcd:', w.degree(), z.degree(), w.gcd(z).degree())
    print('factor degrees mod 71:', [(f.degree(), e) for f, e in reduction(71).factor()[1]])
    print('group orders:', local_group(8).order(), 6**8*factorial(8)//2)
    print('symplectic splitting:', splitting())
