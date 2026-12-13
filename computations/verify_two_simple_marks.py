"""Two-simple-mark base and third-layer rank witness, exact over Q."""
from itertools import product
import sympy as sp


def sample():
    M = sp.Matrix
    A, C = M([[0, -2], [4, -1]]), M([[1, 4], [-3, 2]])
    B, D = M([[-1, 0], [4, -2]]), M([[0, 4], [3, 4]])
    g, h = M([[-16, -2], [-8, -2]]), M([[-8, 6], [-68, -45]])
    j, k = M([[0, 0], [-9, -8]])/2, M([[14, -10], [-6, -78]])/3
    f, i = M([[117, 54], [-169, 370]])/192, M([[6, 17], [0, 0]])/2
    l, m = M([[-87, -11], [12, -20]])/48, M([[-8, 4], [-12, -8]])/7
    return [(A, g, h), (C, j, k), (B, f, i), (D, l, m)]


def block(a, b, c, d):
    return a.row_join(b).col_join(c.row_join(d))


def equations(data):
    (A,g,h), (C,j,k), (B,f,i), (D,l,m) = data
    R, S = C*D+g*i, A*B+j*m
    assert all(v.det() for v in (A,B,C,D,R,S))
    assert block(C,g,j,A)*block(D,m,i,B) == sp.diag(R,S)
    assert block(D,h.T,l,A.T)*block(C,k,f.T,B.T) == sp.diag(R,S.T)
    variables = sp.symbols("z:32")
    groups = []
    for n, (a,b,c) in enumerate(data):
        group = [sp.diag(0,a)]
        for r in range(2):
            off = 8*n+4*r
            group.append(block(sp.zeros(1,1), b[r,:], c[:,r],
                               sp.Matrix(2,2,variables[off:off+4])))
        groups.append(group)
    layers = [[] for _ in range(5)]
    for indices in product(range(3), repeat=4):
        x,y,z,t = indices
        G,Q,F,P = [group[r] for group,r in zip(groups,indices)]
        entry = (G*F-F*G)[y,t] + (Q*P-P*Q)[x,z]
        layers[sum(r != 0 for r in indices)].append(entry)
    assert not any(layers[0]+layers[1]+layers[2])
    M, rhs = sp.linear_eq_to_matrix(layers[3], variables)
    assert M.shape == (32,32) and rhs.is_zero_matrix
    return M, layers[4], variables


if __name__ == "__main__":
    M, _, _ = equations(sample())
    det = M.det(method="domain-ge")
    assert det == sp.Rational(3**12 * 7**2 * 599**4, 2**14)
    print("PASS over Q: both block products and determinant", det)
