"""Hesse coordinates for the triality pencils (symbolic, characteristic zero)."""

import sympy as sp

w, z, y, u, b, k, U = sp.symbols('w z y u b k U')
x, p, q, t = sp.symbols('x p q t')
a = sp.Matrix(sp.symbols('a0:3'))
gamma = (1, w, w**2)
D = sp.diag(1, w**2, w)


def reduce_w(f):
    """Reduce polynomial expressions modulo the third cyclotomic polynomial."""
    return sp.rem(sp.expand(f), w*w+w+1, w)


def conic(v):
    return sp.Matrix([reduce_w(r*v*v-2*v-2*r*r) for r in gamma])


def net():
    N, J = sp.zeros(3), sp.zeros(3)
    for i, r in enumerate(gamma):
        j, l = (i+1) % 3, (i+2) % 3
        N[j, l] = N[l, j] = reduce_w(r*r*a[i])
        J[j, l] = a[i]*(w-w*w)/3
        J[l, j] = -J[j, l]
    return N, J


def determinant_check():
    N, J = net()
    assert (D*J-J*D-N).applyfunc(reduce_w).is_zero_matrix
    assert (3*J**2-a.dot(a)*sp.eye(3)+a*a.T).applyfunc(reduce_w).is_zero_matrix
    M = z*D+y*sp.eye(3)+u*N
    expected = z**3+y**3-(z*a.dot(a)+y*a.dot(D**2*a))*u**2+2*sp.prod(a)*u**3
    assert reduce_w(M.det()-expected) == 0
    product = sp.prod(3+r*r*b+r*U for r in gamma)
    polynomial = reduce_w(product)-27*k**2/4
    assert polynomial == 27+b**3+U**3-9*b*U-27*k**2/4
    assert sp.expand(polynomial.subs({b: 3*t**2, k: 2*(1+t**3)})-(U-6*t)*(U+3*t)**2) == 0
    return polynomial


def coordinates_check():
    v = conic(x)
    G = reduce_w(v.dot(D*v))
    H = reduce_w(v.dot(D**2*v))
    assert reduce_w(v.dot(v)) == 0 and G == -12*x**3+12 and H == 3*x**4+24*x
    phi_v = 2*G*D*v-H*v
    phi = (4-x**3)/(3*x**2)
    for r, s in zip(phi_v, v):
        assert reduce_w(sp.cancel(r+27*x**4*s.subs(x, phi))) == 0
    assert reduce_w(phi_v.dot(D*phi_v)+3*G*H**2) == 0
    assert reduce_w(phi_v.dot(D**2*phi_v)-4*G**3-H**3) == 0
    vp, vq = conic(p), conic(q)
    A = reduce_w(vp.dot(vq))
    assert A == sp.expand(-6*(p-q)**2)
    assert reduce_w(vp.dot(D**2*vq)) == 3*p**2*q**2+12*(p+q)
    AJ = vp*vq.T-vq*vp.T
    num = reduce_w(2*v.dot(D*AJ*v))
    for sign, l, m in [(-1, p, q), (1, q, p)]:
        assert sp.expand(num+sign*2*G*A-72*(p-q)*(x-l)*(x**3+3*m*x**2-4)) == 0
    return phi


def hessian_check():
    f = x**3+y**3+z**3-3*p*x*y*z
    det = sp.hessian(f, (x, y, z)).det()
    assert sp.expand(det+54*(p**2*(x**3+y**3+z**3)-(4-p**3)*x*y*z)) == 0
    cubic = 4*(p**3-1)*t**3+9*p**2*t**2+6*p*t+1
    assert sp.cancel(t**3*(x**3+3*p*x**2-4).subs(x, p+1/t)-cubic) == 0
    assert sp.discriminant(cubic, t) == 432*(p**3-1)
    A, B, C, _ = sp.Poly(cubic, t).all_coeffs()
    j = 256*(B**2-3*A*C)**3/(A**2*sp.discriminant(cubic, t))
    assert sp.cancel(j-27*p**3*(p**3+8)**3/(p**3-1)**3) == 0
    assert sp.cancel(j-1728-27*(p**6-20*p**3-8)**2/(p**3-1)**3) == 0
    return sp.factor(j)


def ratio(v, first, second):
    """Target coordinate (h+2)/(h-2) as a rational function."""
    return ((v-first)*(v**3+3*second*v**2-4) /
            ((v-second)*(v**3+3*first*v**2-4)))


if __name__ == '__main__':
    print('Net:', determinant_check())
    print('Hessian map:', coordinates_check())
    print('j:', hessian_check())
    print('Pencil:', ratio(x, p, q))
