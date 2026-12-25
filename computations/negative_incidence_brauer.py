"""Descent parameters and binary lattice characters at the Gaussian point."""

from itertools import product

import sympy as sp

I = sp.I
R = sp.Matrix([[0, -1], [1, 0]])
G = 2*sp.eye(2)


def descent(ell, c):
    return sp.Matrix([[I, ell, c], [0, -I, 0], [0, 0, 1]])


def identities():
    ell, c, a, d = sp.symbols("ell c a d")
    A = descent(ell, c)
    T = sp.eye(3)
    T[0, 1], T[0, 2] = a, d
    H = sp.diag(I, 1, 1)
    return [A**2 - sp.Matrix([[-1, 0, (1+I)*c], [0, -1, 0], [0, 0, 1]]),
            A**4 - sp.eye(3),
            T*A - descent(ell-2*I*a, c+(1-I)*d)*T,
            H*A - descent(I*ell, I*c)*H]


def rotations():
    # Each column has ordinary squared norm one.
    for entries in product([-1, 0, 1], repeat=4):
        A = sp.Matrix(2, 2, entries)
        if A.det() == 1 and A.T*G*A == G:
            yield A


def characters():
    return list(product([0, 1], repeat=2))


def orbit(char):
    return {tuple((sp.Matrix([char])*A) % 2) for A in rotations()}


def kernel(char):
    if char == (0, 0):
        return sp.eye(2)
    if char == (1, 1):
        return sp.eye(2)+R
    if char == (1, 0):
        return sp.Matrix([[0, -2], [1, 0]])
    if char == (0, 1):
        return sp.diag(1, 2)
    raise ValueError("expected a binary character")


def gram(char):
    A = kernel(char)
    return A.T*G*A


if __name__ == "__main__":
    assert all(sp.expand(A) == sp.zeros(3) for A in identities())
    print("rotations:", len(list(rotations())))
    print("fixed:", [v for v in characters() if len(orbit(v)) == 1])
    for v in characters():
        print(v, tuple(gram(v).diagonal()))
