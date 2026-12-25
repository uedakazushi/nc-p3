"""A zero face residue, the three eigenvalues and the elliptic exception."""
from itertools import permutations, product
from sympy import Matrix, expand, prod, symbols

u, v, w, x, y, z = symbols("u v w x y z")
eigen = (u, v, w)


def differences(s):
    a, b, c = s
    return c-b, a-c, b-a


def contraction():
    p, q, r = differences(eigen)
    return (Matrix([x, y, z]).cross(Matrix([u*x, v*y, w*z]))
            - Matrix([p*y*z, q*x*z, r*x*y])).expand()


def multiplicities():
    return [m for m in product(range(4), repeat=3)
            if sum(m) == 3 and 1 not in m]


def discriminant():
    a, b, c = differences(eigen)
    p, q, r = (a+b)**2, (a+c)**2, a*a
    return expand((p+q+r)**2-4*(p*q+q*r+r*p))


def arithmetic(seq):
    return any(2*a == b+c for a, b, c in permutations(seq))


if __name__ == "__main__":
    print("Contraction", contraction())
    print("Alternative multiplicities to exclude", multiplicities())
    print("Cayley discriminant", discriminant())
