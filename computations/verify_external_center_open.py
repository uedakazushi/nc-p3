#!/usr/bin/env python3
"""Finite-center and Euler-lifting certificates for an external graded tensor.

Input: exact 256-entry Q(i) tensor, as in verify_external_quartic_center.py.
Specify a prime and the residue of i. The exact five central sections are
computed first; all coefficients used in their reduction must be integral
at the selected prime. No external coefficient table is stored or printed.

Checks the entire quotient by four central quartics through degree 16,
four complete 504-by-224 degree-four derivation systems, a semisimple
central fiber, and a smooth plane section of the monic center quartic.
The separately supplied all-degree AS hypothesis is essential for the
characteristic-zero conclusions and for Euler lifting in the manuscript.
This calculation alone neither proves AS nor identifies an AS component.
"""
import argparse
from contextlib import redirect_stdout
from functools import cache
from io import StringIO
from itertools import product
import json
from pathlib import Path

from flint import nmod_mat, nmod_poly
import numpy as np
import sympy as sp

from verify_external_quartic_center import graded_exact_certificate
from verify_quartic_center_order import CentralFiber, plane_section


HILBERT = [1, 4, 10, 20, 31, 40, 44, 40, 31, 20, 10, 4, 1]


class BoundedCentralFiber(CentralFiber):
    def reduce_degree(self, p, n, rules):
        super().reduce_degree(p, n, rules)
        expected = sum(HILBERT[d] for d in range(n % 4, min(n, 12) + 1, 4))
        assert len(self.basis[p, n]) == expected, (p, n, 'central quotient dimension')


def derivation_ranks(rules, prime, i_residue):
    """Fourier blocks delta_p(x)=zeta**p*f_x, with every quadratic rule."""
    rules = np.array(rules, dtype=np.int64).reshape(6, 4, 4)
    basis = {0: [()]}
    prefix = {}

    @cache
    def image(word):
        if not word:
            return np.ones(1, dtype=np.int64)
        return prefix[len(word), word[0]] @ image(word[1:]) % prime

    for degree in range(1, 7):
        width = len(basis[degree-1])
        words = [(a,) + w for a in range(4) for w in basis[degree-1]]
        rows = []
        if degree >= 2:
            for relation in rules:
                for tail in basis[degree-2]:
                    rows.append(np.concatenate([
                        sum((relation[a,b] * image((b,) + tail) for b in range(4)),
                            np.zeros(width, dtype=np.int64)) for a in range(4)
                    ]) % prime)
        if rows:
            table, rank = nmod_mat([r.tolist() for r in rows], prime).rref()
            table = np.array(table.table()[:rank], dtype=np.int64)
            pivots = [int(np.flatnonzero(row)[0]) for row in table]
        else:
            table, pivots = [], []
        free = [j for j in range(len(words)) if j not in pivots]
        assert len(free) == [1,4,10,20,35,56,84][degree]
        projection = np.zeros((len(free), len(words)), dtype=np.int64)
        projection[:,free] = np.eye(len(free), dtype=np.int64)
        for j,k in enumerate(pivots):
            projection[:,k] = -table[j,free] % prime
        basis[degree] = [words[j] for j in free]
        for a in range(4):
            prefix[degree,a] = projection[:,a*width:(a+1)*width]
    left = [prefix[6,a] for a in range(4)]
    right = [np.stack([image(w+(a,)) for w in basis[5]], axis=1) for a in range(4)]
    ranks = []
    for zeta in (1, i_residue, prime-1, -i_residue % prime):
        equations = np.zeros((504,224), dtype=np.int64)
        for r,relation in enumerate(rules):
            for a,b in product(range(4), repeat=2):
                block = equations[84*r:84*(r+1),56*a:56*(a+1)]
                block[:] = (block + relation[a,b]*right[b]) % prime
                block = equations[84*r:84*(r+1),56*b:56*(b+1)]
                block[:] = (block + (zeta*relation[a,b] % prime)*left[a]) % prime
        ranks.append(nmod_mat(equations.tolist(), prime).rank())
    assert ranks == [189]*4
    return ranks


def certificate(data, prime, i_residue):
    assert sp.isprime(prime) and 3 < prime < 1000000
    assert 0 < i_residue < prime and (i_residue*i_residue+1) % prime == 0
    relations, basis, vectors = graded_exact_certificate(data, return_model=True)
    assert len(vectors) == 5

    def residue(value):
        # Gaussian rational coefficients have a unique a+b*i expression.
        a,b = sp.expand(value).as_real_imag()
        a,b = sp.Rational(a),sp.Rational(b)
        assert int(a.q) % prime and int(b.q) % prime
        return (int(a.p)*pow(int(a.q),-1,prime)
                + i_residue*int(b.p)*pow(int(b.q),-1,prime)) % prime

    rows = [[residue(sp.QQ_I.to_sympy(c)) for c in r] for r in relations]
    rules = [[({divmod(j,4):c for j,c in enumerate(r) if c},None) for r in rows]
             for _ in range(4)]
    sections = [[{w:residue(c*phase**p) for w,c in zip(basis,row) if c}
                 for p in range(4)] for phase,row in vectors]
    # Five independent exact sections must remain independent modulo the prime.
    assert nmod_mat([[z[p].get(w,0) for p in range(4) for w in basis]
                     for z in sections],prime).rank() == 5
    chosen = [[{w:(sections[j][p].get(w,0)+(j+1)*sections[4][p].get(w,0)) % prime
                for w in set(sections[j][p]) | set(sections[4][p])}
               for p in range(4)] for j in range(4)]
    quartics = chosen + [sections[4]]
    zero = BoundedCentralFiber(rules, quartics, [0]*4, prime)
    assert zero.fifth_action(quartics[4]).minpoly() == nmod_poly([0,0,0,0,1],prime)
    zero.prefix.cache_clear()
    ranks = derivation_ranks(rows,prime,i_residue)
    fiber = BoundedCentralFiber(rules,quartics,[1,2,3,4],prime)
    action = fiber.fifth_action(quartics[4]);polynomial = action.minpoly()
    assert polynomial.degree() == 4 and action.charpoly() == polynomial**16
    assert polynomial.gcd(polynomial.derivative()).degree() == 0
    assert fiber.center_dimension() == 4 and fiber.trace_rank() == 64
    fiber.prefix.cache_clear()
    with redirect_stdout(StringIO()):
        plane_section(rules,quartics,prime)
    return {
        'coefficient_field':'Q(i)', 'prime':prime, 'i_residue':i_residue,
        'exact_quartic_center_dimension':5,
        'integral_reduction_of_exact_sections':True,
        'four_center_quotient_hilbert_coefficients':HILBERT+[0],
        'all_four_positions_checked_through_degree':16,
        'derivation_fourier_system_shape':[504,224],
        'derivation_fourier_ranks':ranks,
        'degree_four_derivation_dimension_upper_bound':140,
        'zero_fiber_fifth_center_minimal_polynomial':'T^4',
        'nonzero_fiber_center_dimension':4,
        'nonzero_fiber_corner_trace_rank':64,
        'nonzero_fiber_quartic_squarefree':True,
        'plane_quartic_smooth_on_all_projective_charts':True,
        'scope':'Finite certificate; characteristic-zero freeness, all-order lifting, '
                'and center/PI conclusions require the manuscript and its separate AS input. '
                'No component identification.'
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    parser.add_argument('--prime',required=True,type=int)
    parser.add_argument('--i-residue',required=True,type=int)
    args = parser.parse_args()
    print(json.dumps({'status':'PASS',**certificate(
        json.loads(Path(args.input).read_text()),args.prime,args.i_residue)},indent=2))
