"""Exact comparisons over Q. Inputs are length-20 multiplication tables, not AS tests.

Elements are column vectors, U is 20 by 4, rows of Z are covectors. The
comparison expects three spaces in a common point algebra for each window.
"""
from itertools import combinations_with_replacement
from flint import fmpq_mat as Mat


def matrix(m, n, entry):
    return Mat(m, n, [entry(i, j) for i in range(m) for j in range(n)])


def column(A, j):
    return matrix(A.nrows(), 1, lambda i, _: A[i, j])


def columns(vectors):
    vectors = list(vectors)
    return matrix(vectors[0].nrows(), len(vectors), lambda i, j: vectors[j][i, 0])


def identity(n):
    return matrix(n, n, lambda i, j: int(i == j))


def kernel(A):
    B, r = A.rref()
    n = B.ncols()
    pivots = [next(j for j in range(n) if B[i, j]) for i in range(r)]
    free = [j for j in range(n) if j not in pivots]
    X = Mat(n, len(free))
    for k, j in enumerate(free):
        X[j, k] = 1
        for i, p in enumerate(pivots):
            X[p, k] = -B[i, j]
    return X


class Algebra:
    def __init__(self, one, basis_products):
        self.one = one
        self.ops = list(basis_products)
        self.eye = identity(20)
        if len(self.ops) != 20 or self.mul(one) != self.eye:
            raise ValueError("expected a length-20 algebra with identity")
        for i, M in enumerate(self.ops):
            for j in range(i):
                N = self.ops[j]
                if column(M, j) != column(N, i) or M*N != N*M:
                    raise ValueError("not commutative associative")
        self.trace = Mat([[sum(M[j, j] for j in range(20)) for M in self.ops]])
        self.pair = columns((self.trace*M).transpose() for M in self.ops)

    def mul(self, a):
        return sum((M*a[i, 0] for i, M in enumerate(self.ops) if a[i, 0]), Mat(20, 20))

    def tensor_product(self, A, B):
        # Multiply tensors in D x D (first and second index are tensor legs).
        return sum((M*B*self.mul(column(A.transpose(), i)).transpose()
                    for i, M in enumerate(self.ops)), Mat(20, 20))

    def test_matrix(self, U, Z):
        rows = [(Z*self.mul(column(U, j))).tolist() for j in range(4)]
        return Mat([rows[j][i] for i in range(Z.nrows()) for j in range(4)])

    def rank(self, U, W):
        return self.test_matrix(U, kernel(W.transpose()).transpose()).rank()

    def gradient(self, U, Z):
        B = self.test_matrix(U, Z)
        if B.nrows() != 20 or B.rank() != 19:
            raise ValueError("need a corank-one square matrix")
        left = Mat(5, 4, kernel(B.transpose()).entries())
        return self.mul(kernel(B))*U*left.transpose()  # common scalar suppressed

    def involution3(self, U):
        ops = [self.mul(column(U, i)) for i in range(4)]

        def product(indices):
            x = self.one
            for i in indices:
                x = ops[i]*x
            return x

        mon = list(combinations_with_replacement(range(4), 3))
        V = columns(product(I) for I in mon).inv()
        H = -3*self.eye
        for i in range(4):
            diff = columns(product(I[:I.index(i)] + I[I.index(i)+1:])*I.count(i)
                           if i in I else Mat(20, 1) for I in mon)
            H += diff*V*ops[i]
        return H

    def weights(self, U):
        if not self.pair.det():
            raise ValueError("ordinary trace requires a reduced algebra")
        K = self.pair.inv()*self.involution3(U).transpose()
        return self.tensor_product(K, K.transpose())

    def signature(self, U):
        """Breadth-first multiplicative basis from the first 19 row moments."""
        C = self.weights(U)
        basis = [self.one]
        # Start with the second moment. The first always equals 9.
        if C*self.trace.transpose() != 9*self.one:
            raise ValueError("unexpected row sums")
        power = C
        for m in range(2, 20):
            power = self.tensor_product(power, C)
            M = self.mul(power*self.trace.transpose())
            i = 0
            while i < len(basis):
                v = M*basis[i]
                if columns(basis + [v]).rank() > len(basis):
                    basis.append(v)
                    if len(basis) == 20:
                        return columns(basis)
                i += 1
        return columns(basis)


def compare(A, U, B, W):
    """True/False on the separating open, None for two unseparated inputs."""
    if len(U) != 3 or len(W) != 3:
        raise ValueError("three positions required")
    X, Y = A.signature(U[0]), B.signature(W[0])
    if X.ncols() != Y.ncols():
        return False
    if X.ncols() < 20:
        return None
    phi = Y*X.inv()
    if phi*A.one != B.one:
        return False
    for j, M in enumerate(A.ops):
        if phi*M != B.mul(column(phi, j))*phi:
            return False
    return all(B.rank(phi*u, w) == 19 for u, w in zip(U, W))
