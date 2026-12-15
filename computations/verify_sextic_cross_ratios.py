"""PBW on four marked fibres, polynomial certificates and rational identities."""
import sympy as s

p, q, a, b, c, d, e, f, X, Y = s.symbols("p q a b c d e f X Y")
V = s.Matrix([[1, 0], [0, 1], [1, 1], [1, p]])
U = V.subs(p, q)
J = s.Matrix([[0, 1], [-1, 0],])
n = s.Matrix([X, Y])
kron = s.kronecker_product


def equal(A, B):
    assert all(s.cancel(x) == 0 for x in A-B)


def frame(V, U):
    return s.Matrix(4, 4, lambda i, j: V[i, j//2]*U[i, j%2])


def transport(V, U, left, right):
    F = frame(V, U).inv()
    T = s.Matrix(4, 4, lambda i, j: sum(
        V[i, k//2]*U[j, k%2]*F[k, j] for k in range(4))) - s.eye(4)
    perp = V[2:, :].row_join(-s.eye(2))
    return (perp*s.diag(*right)*T*s.diag(*left)*V*(p-q)).applyfunc(s.cancel)


def rank_check():
    left, right = [1, a, b, c], [1, d, e, f]
    eq = transport(V, U, left, right).col_join(transport(U, V, right, left))
    terms = [left[i]*right[j] for i in range(4) for j in range(4) if i != j]
    H = s.Matrix(8, 12, lambda i, j: s.Poly(eq[i], a, b, c, d, e, f)
                 .coeff_monomial(terms[j]))
    equal(H*s.Matrix(terms), s.Matrix(list(eq)))
    for k in range(4):
        star = s.Matrix([int(k in (i, j)) for i in range(4)
                         for j in range(4) if i != j])
        equal(H*star, s.zeros(8, 1))
    det = H[:, [0, 1, 2, 3, 4, 5, 6, 8]].det(method='domain-ge')
    assert s.expand(det + 2*p*q*(p-1)*(q-1)*(p-q)**4*(p+q)*(p+q-2)
                    *(2*p*q-p-q)) == 0
    S = H.subs(q, -p)
    det = S[:7, [0, 1, 2, 3, 4, 5, 8]].det(method='domain-ge')
    assert s.expand(det + 64*p**8*(p-1)) == 0
    equal(S*s.Matrix([1, 1, 1, 1, 1, -1, 2, 0, 0, 0, 0, 0]), s.zeros(8, 1))
    P, Q = p*(b-1)*(e-1), (b+1)*(e+1)
    equal(eq.subs({a: -1, d: -1, c: -b, f: -e, q: -p}),
          s.Matrix([[P+Q, p*(P+Q)], [p*(P+Q), p*(P+Q)],
                    [P-Q, -p*(P-Q)], [-p*(P-Q), -p*(P-Q)]]))


directions = U.subs(q, -p)
F = frame(V, directions).T
signs = [s.Matrix([1, -1, 1, -1]), s.Matrix([1, -1, -1, 1])]
matrices = [(F*s.diag(*r)*F.inv()).applyfunc(s.factor) for r in signs]
u = s.symbols('u:4')


def blocks(M, j):
    return M[j::2, 0::2]*X + M[j::2, 1::2]*Y


def split_check():
    swap = s.eye(4)[:, [0, 2, 1, 3]]
    for i in range(2):
        M, L = matrices[i], matrices[1-i]
        middle = s.Matrix(4, 4, lambda k, j:
                          M[2*(j//2)+(k%2), 2*(k//2)+(j%2)])
        assert s.cancel(middle.det() - p**(4*i-2)) == 0
        for A, B in [(M, L), (swap*L*swap, swap*M*swap)]:
            equal(blocks(A, 0)*blocks(B, 1), blocks(A, 1)*blocks(B, 0))
        for A, z in [(M, -p), (swap*M*swap, p)]:
            det = (X*blocks(A, 1)-Y*blocks(A, 0)).det()
            ratio = s.cancel(det/(X*Y*(Y-X)*(Y-z*X)))
            assert ratio in [2/p, -2/p, 2, -2]


def section(i):
    v = s.Matrix(u)
    for j in range(i):
        v = v.multiply_elementwise(signs[j % 2])
    return s.Matrix([sum(v[j]*V[j, k]*(X if j != 1 else Y)**2
                         / (directions[j, 0]*Y-directions[j, 1]*X)
                         for j in range(4)) for k in range(2)])


def edge(i):
    A, B = section(i), section(i+1)
    D = (kron(A, n)-matrices[i]*kron(B, n)).applyfunc(s.cancel)
    marks = []
    for j in range(4):
        v = V[j, :].T
        lin = (signs[i][j]*v.T*J*B + A.T*J*v)[0]
        marks.append(s.cancel(lin).subs({X: directions[j, 0], Y: directions[j, 1]}))
    h = (s.Matrix(marks).T*F.inv()).applyfunc(s.factor)
    return D, h


def poles():
    # Terms with exactly one tangent letter in the TTN overlap.
    M, L = matrices
    D, h = edge(0)
    E, g = edge(1)
    P, Q = [[blocks(A, j) for j in range(2)] for A in (M, L)]
    A, B = [H*kron(s.eye(2), n) for H in (h, g)]
    rows = []
    for k in range(2):
        R, S = s.zeros(2), -A*Q[k]
        for j in range(2):
            R += P[j].T*J*L[k::2, j::2]
            S += D[j::2, :].T*J*L[k::2, j::2]
            for m in range(2):
                v = E[k::2, :].applyfunc(lambda x: s.expand(x).coeff(
                    X, 2-j-m).coeff(Y, j+m)/(2 if j != m else 1))
                S += (J*v).T*P[j]*Q[m]
        equal(R, R[0, 1]*J)
        rows.append((S+R[0, 1]*B).applyfunc(s.cancel))
    coeff = lambda k, j, t: s.Poly(rows[k][j], X, Y).coeff_monomial(t)
    equal(s.Matrix([coeff(0, 1, X**2), coeff(1, 0, Y**2),
                    coeff(0, 1, X*Y), coeff(1, 0, X*Y)]),
          -2*s.Matrix([p*u[1]+u[0], p*u[1]-u[0], -u[0]+u[1]+u[2],
                       p**2*u[1]+u[0]+u[3]]))


if __name__ == "__main__":
    rank_check()
    split_check()
    poles()
    print("PASS: two minors, transport, PBW, Frobenius, quartic pencils and poles")
