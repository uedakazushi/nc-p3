"""An open rank certificate for the hyperplane family of a Walsh quartic.

Reuses the local center chart from verify_thirty_central_nodes.  No output
of the central-form computation is used as a precomputed input here.
"""

from itertools import product

import numpy as np
import sympy as sp

from verify_thirty_central_nodes import DIGITS, MOD, central_form, lower_rank


X = sp.symbols("a b c d z")
SLICE = sum((i+1)*x for i, x in enumerate(X[:4]))


def exponents(d):
    return [v for v in product(range(d+1), repeat=4) if sum(v) == d]


def matrix(form, linear=SLICE):
    """Degree-five multiples of the five restricted cubic derivatives."""
    columns = {v: i for i, v in enumerate(exponents(5))}
    result = np.zeros((50, 56), dtype=np.int64)
    for j, x in enumerate(X):
        terms = sp.Poly(sp.diff(form, x).subs(X[4], linear), *X[:4]).terms()
        for i, m in enumerate(exponents(2)):
            for e, coeff in terms:
                dest = tuple(a+b for a, b in zip(m, e))
                result[10*j+i, columns[dest]] = int(coeff) % MOD
    return result


def counts():
    """Lift v^2/2 == 1 mod two to norm 3 mod four in ten planes."""
    anisotropic = [0]
    for n in range(10):
        hits = anisotropic[-1]
        anisotropic.append(3*hits + (4**n - hits))
    assert anisotropic[-1] == 2**9*(2**10-1)
    return anisotropic[-1]*2**19


def certify(form):
    a = matrix(form)
    ranks = lower_rank(a, DIGITS)
    print("Degree five", a.shape, ranks)
    print("Marked classes and centers", counts(), counts()//2)
    assert ranks == [48, 0, 2]
    return ranks


if __name__ == "__main__":
    certify(central_form())
