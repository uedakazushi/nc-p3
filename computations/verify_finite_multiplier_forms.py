"""Exact controls for determinants, three multipliers and moment separation."""
from random import Random
from math import factorial
from finite_multiplier_forms import Algebra, Mat, column, compare, identity, kernel, matrix


def quotient(b):
    # Q[t]/(t^20-b).
    return Algebra(column(identity(20), 0),
                   [matrix(20, 20, lambda i, j: (1 if k+j < 20 else b)
                           if (k+j) % 20 == i else 0) for k in range(20)])


def random_matrix(seed, n, m):
    rng = Random(seed)
    return Mat(n, m, [rng.randrange(-2, 3) for _ in range(n*m)])


def forms(D, U, W, a):
    assert D.involution3(U)**2 == 9*identity(20)
    assert D.involution3(W)**2 == 9*identity(20)
    A = D.mul(a)
    assert A.det()
    V = A*U
    assert D.rank(U, V) == 19 and D.rank(U, W) == 20
    Z = random_matrix(88, 5, 16)*kernel(V.transpose()).transpose()
    J = D.gradient(U, Z)
    assert J.rank() == 4 and kernel(V.transpose()).transpose()*J == Mat(16, 5)
    assert D.test_matrix(W, Z).det()
    T = random_matrix(35, 5, 20)
    assert D.test_matrix(U, T).det()
    assert D.test_matrix(V, T) == D.test_matrix(U, T)*A


def main():
    local = quotient(0)
    U = matrix(20, 4, lambda i, j: factorial(19)//factorial(i)*(0, 1, 4, 16)[j]**i)
    W = random_matrix(9, 20, 4)
    a = local.one + column(identity(20), 1)
    forms(local, U, W, a)
    try:
        local.signature(U)
        raise AssertionError("degenerate trace accepted")
    except ValueError as exc:
        assert "reduced" in str(exc)
    print("PASS local length 20, gradient recovery and nonunit trace guard")
    field = quotient(2)
    X = random_matrix(103, 20, 4)
    forms(field, X, W, a)
    # Use a different power basis, t' = 2t. t -> t'/2.
    other = quotient(2**21)
    phi = matrix(20, 20, lambda i, j: 2**(19-i) if i == j else 0)/2**19
    Y = other.mul(a)*phi*X*random_matrix(44, 4, 4)
    assert field.signature(X).ncols() == 20
    assert compare(field, [X, W, X], other, [Y, phi*W, Y]) is True
    assert compare(field, [X, W, X], other, [Y, Y, Y]) is False
    print("PASS nonsplit field, independent basis changes, yes and no")
    from verify_finite_square_chart import frame
    split = Algebra(Mat(20, 1, [1]*20),
                    [matrix(20, 20, lambda i, j: int(i == j == k)) for k in range(20)])
    F, G = [Mat(20, 4, list(map(int, v))) for v in frame()]
    assert split.weights(F) == split.weights(G)
    count = split.signature(F).ncols()
    assert count < 20 and compare(split, [F, G, F], split, [G, F, G]) is None
    print("PASS symmetric configuration, exceptional dimension", count)


if __name__ == "__main__":
    main()
