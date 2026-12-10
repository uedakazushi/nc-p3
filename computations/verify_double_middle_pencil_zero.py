"""Exact four-step reconstruction for the zero central tensor in a 0112 window."""
import sympy as sp


def verify():
    b0, b1 = sp.symbols('b0 b1', nonzero=True)
    M = sp.Matrix(2, 2, sp.symbols('m:4'))
    C = sp.Matrix(2, 2, sp.symbols('c:4'))
    A = [sp.eye(2), sp.eye(2), sp.eye(2), M]
    b = [b0, b1, -1/b0, -1/b1]
    B = [b[i]*A[i] for i in range(4)]
    expected = [C, b[3]*M.T*C.inv().T, b0/b[3]*M.inv()*C,
                b1*b[3]/b0*M.T*C.inv().T*M, M.inv()*C*M.inv().T]
    for i in range(4):
        assert b[i]*b[(i+2) % 4] == -1
        actual = B[(i+3) % 4].T * expected[i].inv().T * A[(i+1) % 4]
        assert all(sp.cancel(v) == 0 for v in actual-expected[i+1])
    print('PASS: all four rational matrix identities over Q[b0,b1,M,C], '
          'localized at b0*b1*det(M)*det(C); final condition M*C*M^T=C.')


if __name__ == '__main__':
    verify()
