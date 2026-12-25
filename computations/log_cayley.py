"""Projection of the Cayley cubic and the pencil through a projective frame."""
from itertools import permutations

from sympy import Matrix, discriminant, expand, prod, symbols

a, b, c, z = symbols("a b c z")
values = (a, b, c, -a-b-c)
t = symbols("t1:5")


def pair_sums(seq):
    return tuple(seq[0]+q for q in seq[1:])


def pencil(coords):
    i, j, k, l = coords
    return (i-j)*(k-l), (i-k)*(j-l)


def branch(seq, coords):
    u, v, w = pair_sums(seq)
    x, y = pencil(coords)
    return u**2*y*(y-x) + v**2*x*(x-y) + w**2*x*y


def residual():
    quad = sum(values[i]*prod(z+t[j] for j in range(4) if i != j) for i in range(4))
    return expand(discriminant(expand(quad), z)-branch(values, t))


def pencil_discriminant(seq):
    u, v, w = pair_sums(seq)
    return expand((w**2-u**2-v**2)**2-4*u**2*v**2)


def recover(u, v, w):
    return Matrix([u+v+w, u-v-w, -u+v-w, -u-v+w])/2


def frames():
    for perm in permutations(range(4)):
        seq = tuple(values[i] for i in perm)
        coords = tuple(t[i] for i in perm)
        yield expand(branch(seq, coords)-branch(values, t))


if __name__ == "__main__":
    print("Branch residual", residual())
    print("Binary discriminant", pencil_discriminant(values).factor())
    print("Inverse", recover(*pair_sums(values)))
    print("Frame changes", sum(test == 0 for test in frames()))
