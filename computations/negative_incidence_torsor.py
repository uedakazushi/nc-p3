"""Order four lifts, the two K3 models, and the index of the genus one pencil."""
import sympy as sp

a, b, h = sp.symbols('a b h')
I = sp.I


def action(h):
    return sp.Matrix([[I, h], [0, -I]])


def change():
    P = sp.Matrix([[1/(1+I), 0], [1/(1+I), 1]])
    M = sp.Matrix([[0, I], [I, 0]])
    return (P.inv()*M*P).applyfunc(sp.simplify)


def checks():
    J = a**2-b**2
    W = a**2*b**2
    yield (1-W)**2-J**2-(a**4-1)*(b**4-1)
    yield action(h)**2+sp.eye(2)
    yield action(h).det()-1
    yield change()-action(I-1)
    M = sp.Matrix([[I, -1], [0, 1]])
    yield M*action(I-1)-action(I-1)*M
    yield M**4-sp.eye(2)


def singularities():
    M = change()
    a = sp.Abs((sp.eye(2)-M).det())**2
    b = sp.Abs((sp.eye(2)-M*M).det())**2
    return a, (b-a)/2


def roots(n, leg):
    # n-1 vertices in a path; attach the last to the indicated index.
    A = -2*sp.eye(n)
    for i in range(n-2):
        A[i, i+1] = A[i+1, i] = 1
    A[n-1, leg] = A[leg, n-1] = 1
    return A


def discriminant(index):
    vertical = sp.diag(roots(7, 2), roots(7, 2), roots(4, 1))
    v = sp.zeros(18, 1)
    v[1], v[13], v[17] = 1, 2, 1
    block = vertical.row_join(v).row_join(sp.zeros(18, 1))
    gram = block.col_join(v.T.row_join(sp.Matrix([[-2, index]])))
    gram = gram.col_join(sp.Matrix([[0]*18+[index, 0]]))
    return abs(gram.to_DM().det())//4


if __name__ == '__main__':
    assert all(sp.simplify(x) in [0, sp.zeros(2)] for x in checks())
    print('singularities:', singularities())
    print('discriminants:', [discriminant(i) for i in (1, 2)])
