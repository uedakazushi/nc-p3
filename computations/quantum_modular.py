"""The Gaussian unitary group, its action on the six members and the level-four j-map."""
from functools import cache
from itertools import product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from quantum_gaussian import BASE, I, apply, reduce, nodes


def inner(u, v):
    x, y = u
    b, c = v
    return (y.conjugate()*c+(y-(1+I)*x).conjugate()*(c-(1+I)*b)).expand()


@cache
def unitary():
    # Norm two gives |y| and |y-(1+i)x| at most sqrt(2), hence |x| <= 2.
    cols = [(a+I*b, c+I*d) for a, b, c, d in product(range(-2, 3), repeat=4)]
    short = [u for u in cols if inner(u, u) == 2]
    return [sp.Matrix.hstack(sp.Matrix(u), sp.Matrix(v))
            for u, v in product(short, repeat=2) if inner(u, v) == I-1]


@cache
def action():
    pairs = nodes()
    image = set()
    fixed = []
    for m in unitary():
        linear = {p: apply(m, p) for p in set.union(*pairs) | BASE}
        for k in BASE:
            def act(p):
                return tuple(reduce(x+y) for x, y in zip(linear[p], k))
            perm = tuple(pairs.index({act(p) for p in pair}) for pair in pairs)
            image.add(perm)
            if perm == tuple(range(6)):
                fixed.append(tuple(act(p) for p in BASE))
    return len(image), len(fixed), len(set(fixed))


def modular():
    z = sp.Symbol('z')
    t = (2*z/(1+z*z))**2
    return sp.factor(256*(1-t+t*t)**3/(t*t*(1-t)**2))


if __name__ == '__main__':
    print('unitary order:', len(unitary()))
    print('image, kernel, kernel action on base points:', action())
    print('j:', modular())
