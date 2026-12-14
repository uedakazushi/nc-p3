"""Symbolic pivots of the four odd equations for both overlap charts."""

from itertools import product
from sympy import Matrix, eye, symbols


def verify():
    # Divide the four commutators by their eigenvalue differences.
    # All off-diagonal block multipliers can be taken independently nonzero.
    s, t, a, b, c, d, e, f, g, h = symbols("s t a b c d e f g h", nonzero=True)
    u, v = eye(2).columnspace()
    A, B, C, D = u*(u.T+s*v.T), v*v.T, u*u.T, v*(v.T+t*u.T)
    j, l = a*u*(v.T+t*u.T), b*(u+s*v)*u.T
    G, F = c*u*v.T, d*A
    m, k = e*u*v.T, f*v*v.T
    i, H = g*u*(v.T+t*u.T), h*v*v.T
    blocks = {name: [Matrix(2, 2, lambda r, q: symbols(f"{name}{idx}{r+1}{q+1}"))
                     for idx in (1, 2)] for name in "XYZT"}
    X, Y, Z, T = blocks.values()
    equations = {}
    for x, y, z in product(range(2), repeat=3):
        triple = f"{x+1}{y+1}{z+1}"
        equations[1, triple] = ((A*Z[y]-Z[y]*A)[x,z] + (j*T[z])[x,y] - (l*Y[x])[z,y])
        equations[2, triple] = ((C*T[z]-T[z]*C)[x,y] + (G*Z[y])[x,z] - (F*X[x])[y,z])
        equations[3, triple] = ((X[x]*B-B*X[x])[y,z] + (Y[y]*m)[x,z] - (T[z]*k)[x,y])
        equations[4, triple] = ((Y[y]*D-D*Y[y])[x,z] + (X[x]*i)[y,z] - (Z[z]*H)[y,x])
    rows = [
        (2, "121 122", "Z221 Z222"),
        (3, "121 122 222", "X121 Y211 Y221"),
        (1, "211 111", "Z121 Y111"),
        (2, "111", "X111"),
        (4, "112", "Y112"),
        (1, "121", "T122"),
        (3, "221", "X221"),
        (2, "211 212", "X211 X212"),
        (3, "112 212", "X112 Y121"),
        (4, "122 212", "Y212 Z212"),
        (2, "112", "Z122"),
        (4, "211 221", "Y122 Y222"),
        (1, "112 122", "Z111 Z211"),
    ]
    zero = {var: 0 for matrix in T for var in matrix if var != T[0][1,1]}
    zero.update({X[0][1,1]: 0, X[1][1,1]: 0, Z[0][0,1]: 0})
    assert len(zero) == 10
    for number, indices, names in rows:
        for triple, name in zip(indices.split(), names.split(), strict=True):
            var = symbols(name)
            value = equations[number, triple].xreplace(zero).expand()
            pivot = value.coeff(var)
            assert var not in zero and value == pivot*var and pivot.is_nonzero
            zero[var] = 0
    assert set(zero) == {var for pair in blocks.values() for matrix in pair for var in matrix}
    print("PASS: 22 symbolic nonzero pivots after fixing ten coordinates")

    # Diagonal case: impose the two zero cross columns of Z.
    # The original equations are polynomial; no division by s or t here.
    zero = {s: 0, t: 0}
    zero.update({z: 0 for matrix in Z for z in (matrix[0, 1], matrix[1, 0])})
    unknown = {x for pair in blocks.values() for matrix in pair for x in matrix}
    while True:
        previous = len(zero)
        for row in equations.values():
            value = row.xreplace(zero).expand()
            remaining = value.free_symbols & unknown
            if len(remaining) == 1:
                var, = remaining
                pivot = value.coeff(var)
                if pivot.is_nonzero and value == pivot*var:
                    zero[var] = 0
        if previous == len(zero):
            break
    projected = {var for pair in (X, Y) for matrix in pair for var in matrix}
    assert projected - zero.keys() == {matrix[1, 1] for matrix in X + Y}
    print("PASS: diagonal projection rank at most 4 + 4 = 8")


if __name__ == "__main__":
    verify()
