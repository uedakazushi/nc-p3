"""Universal mixed PBW overlap for a planar double line, over Z."""
from sympy import Matrix, eye, symbols, zeros

J = Matrix([[0, 1], [-1, 0]])
K = Matrix(2, 2, symbols("k:4"))
L = Matrix(2, 2, symbols("l:4"))
n = Matrix(symbols("n:2"))
z = Matrix(symbols("z:2"))


def mixed(matrix, i, j, a, b):
    """Coefficient of n_a t'_b in the rewrite of t_i n'_j."""
    return int(i == b and j == a) + matrix[i, j] * J[b, a]


def reduce_three(i, j, k):
    return sum(mixed(K, i, j, a, b) * mixed(L, b, k, c, d)
               * n[a] * n[c] * z[d]
               for a in range(2) for b in range(2)
               for c in range(2) for d in range(2))


def check():
    overlap = Matrix([reduce_three(i, 0, 1) - reduce_three(i, 1, 0)
                      for i in range(2)])
    expected = (K - L + K * J * L.T) * J * n * (z.T * J * n)[0]
    assert (overlap - expected).expand() == zeros(2, 1)
    S = K.subs(K[1, 0], K[0, 1])
    assert (S * J * S - S.det() * J).expand() == zeros(2)
    assert ((eye(2) + S*J)*(eye(2) - S*J)
            - (1 + S.det())*eye(2)).expand() == zeros(2)
    G = Matrix(2, 2, symbols("g:4"))
    E = Matrix.diag(1, 0)
    a, b, c, d = G
    assert G*E*G.T - G.det()*E == Matrix([[a*a - a*d + b*c, a*c],
                                          [a*c, c*c]])
    print("PASS: mixed overlap, symmetric determinant, four-shift constraint")


if __name__ == "__main__":
    check()
