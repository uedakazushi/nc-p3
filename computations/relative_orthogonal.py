"""Integral unipotents for the rank eleven orthogonal local system."""
from itertools import product

from sympy import Matrix, diag, eye, zeros


def lattice():
    hyperbolic = Matrix([[0, 1], [1, 0]])
    cartan = 2*eye(7)
    for i, j in [(k, k+1) for k in range(5)] + [(2, 6)]:
        cartan[i, j] = cartan[j, i] = -1
    return diag(hyperbolic, 2*hyperbolic, -2*cartan)


def generator(gram, i, j):
    basis = eye(gram.rows)
    return (basis[:, j]*basis[:, i].T - basis[:, i]*basis[:, j].T)*gram


def operators(gram):
    return [[generator(gram, i, j) for j in range(2, gram.rows)]
            for i in (0, 1)]


def dimensions(gram):
    a, b = operators(gram)
    mixed = [d*g-g*d for d, g in product(a, b)]
    total = Matrix.hstack(*(m.reshape(gram.rows**2, 1) for m in a+b+mixed))
    return len(a), len(b), total.to_DM().rank()


if __name__ == "__main__":
    form = lattice()
    print("determinant", form.det())
    print("two families and Lie span", dimensions(form))
