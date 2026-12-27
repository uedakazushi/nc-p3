"""Direct Schur construction of the two ordinary structures over the point of X_6 in Bell coordinates."""
from itertools import product
import sympy as sp

u = sp.Symbol("u")
pairs = list(product(range(2), repeat=2))


def red(a):
    p, q = sp.fraction(sp.cancel(a))
    return sp.rem(p*sp.invert(q, u**4+1, u), u**4+1, u)


def rotate(w):
    return w[-1:]+w[:-1]


def check(delta):
    exponents = [1, 5, delta-1, delta-5]
    W = {}

    def shifted(w, value):
        return red(-value*u**(exponents[w[-1]] % 8))

    def fill(w, value):
        for _ in range(4):
            assert w not in W
            W[w] = value
            value = shifted(w, value)
            w = rotate(w)
        assert W[w] == value

    fill((0,0,0,1), 1)
    fill((0,1,1,1), 1)
    for a,b in pairs:
        fill((a,a+2,b+2,b), (-1 if not delta else 1)**b)

    def mat(i,j,k,l):
        return sp.Matrix([[W.get((a+i,b+j,c+k,d+l),0) for c,d in pairs] for a,b in pairs])

    P, B, C = mat(0,0,0,0), mat(0,0,2,2), mat(2,2,0,0)
    assert red(P.det()) == 2 and red(B.det()) and red(C.det())
    Q = (C*P.inv()*B).applyfunc(red)
    for i,(a,b) in enumerate(pairs):
        for j,(c,d) in enumerate(pairs):
            W[a+2,b+2,c+2,d+2] = Q[i,j]
    for w in product(range(4), repeat=4):
        assert W.get(rotate(w),0) == shifted(w,W.get(w,0))
    for side in [0,2]:
        M = mat(side,2-side,2-side,side)
        assert all(bool(M[i,j]) == (i in (0,3) and j in (0,3))
                   for i,j in product(range(4),repeat=2))
        assert red(M[0,0]*M[3,3]-M[0,3]*M[3,0]) == 0
    J = sp.kronecker_product(*[sp.Matrix([[0,1],[-1,0]])]*2)
    assert list(map(red,(J*P.T*J*P).charpoly().all_coeffs())) == [1,0,-12,0,4]
    print('PASS: delta',delta,'mixed rank 4, pure ranks 1,1, rotation and simple Gram roots')


if __name__ == '__main__':
    assert __debug__
    b = (u**5-u**4+3*u**3-7*u**2+6*u-2)/2
    c = (u**3+u**2+3*u-1)/2
    assert sp.gcd((u**2+1)**3-4*u**3, 4*(1+b*b+c*c+u*u),u)==1
    for delta in (0,4):
        check(delta)
