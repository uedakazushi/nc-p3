"""Symbolic checks of the Cremona syzygy and the finite fibre estimate at the conductor direction."""
import sympy as sp


def main():
    x,y,z=sp.symbols('x y z')
    coordinates=sp.Matrix([y*z,x*z,x*y])
    syzygy=sp.Matrix([[x,x],[-y,0],[0,-z]])
    assert syzygy.T*coordinates == sp.zeros(2,1)
    a,b,c,d=sp.symbols('a b c d')
    transition=sp.Matrix([[a,b],[c,d]])
    matrix=syzygy*transition
    assert (matrix[:,0].cross(matrix[:,1])-coordinates*transition.det()).applyfunc(sp.expand)==sp.zeros(3,1)
    for pt in [(1,0,0),(0,1,0),(0,0,1)]:
        assert syzygy.subs(dict(zip((x,y,z),pt))).rank()==1
    # In local coordinates where a surviving linear term is y, the transverse
    # quadratic initial on its zero line is a nonzero scalar multiple of x².
    a0,a1,a2,curvature=sp.symbols('a0 a1 a2 curvature')
    tangent_expansion=sp.expand((a0*x*x+a1*x*y+a2*y*y).subs(y,curvature*x*x))
    assert tangent_expansion.coeff(x,2)==a0
    assert (2*7-3)+(3+3+1) == 18 < 20
    print('Verified the linear Hilbert–Burch factorization, fibre order, and mark bound.')


if __name__=='__main__':
    main()

"""Factor the three directional minors in the residual-axis coordinates."""
import sympy as sp
u,v,w,A,B,C,E,s,P = sp.symbols('u v w A B C E s P')
l=A*v+B*w
r1=u
r2=C*u+E*v
rp=r1+s*r2
n11=P-2*s*l*r1-s**2*l*r2
matrix=sp.Matrix([[n11,l*r1],[l*r1,l*r2],[w*r1,w*r2]])
G=r2*P-l*rp**2
assert sp.expand(matrix[:2,:].det()-l*G)==0
assert sp.expand(matrix.extract([0,2],[0,1]).det()-w*G)==0
assert matrix[1:,:].det()==0
assert sp.expand(sp.diff(G,w)+B*rp**2)==0
print("Residual-axis rectangle, cubic factor and squared tangent computed.")

"""Check the cuspidal normalization, its two rank-one equations and their degrees."""
import sympy as sp

U, V, t = sp.symbols("U V t")
k, W, P, r1, r2 = sp.symbols("k W P r1 r2")
A, B, alpha, b, d1, d2 = sp.symbols("A B alpha b d1 d2")
a1, a2, a3, a4, a5, a6 = sp.symbols("a1:7")


def pullback_quadratic(first, second, third, include_w_square):
    result = (a1 * first**2 + a2 * first * second + a3 * second**2
              + a4 * first * third + a5 * second * third)
    return result + (a6 * third**2 if include_w_square else 0)


def equal(left, right):
    assert sp.expand(left - right) == 0


z = (U * k**2, V * k**2, W)
equal(k**6 * r2 * P - (A * z[1] + B * z[2]) * k**6,
      k**6 * (r2 * P - A * V * k**2 - B * W))
c33 = pullback_quadratic(*z, include_w_square=True)
q1 = pullback_quadratic(*z, include_w_square=False)
q2 = q1.subs(dict(zip((a1, a2, a3, a4, a5), sp.symbols("h1:6"))))
L = d1 * U * r2 - d2 * V * r1
K = sp.cancel((r2 * q1 - r1 * q2) / k**2)
assert sp.denom(K) == 1

first = P * (b * t * W + c33) - alpha**2 * W**2 * k**2
second = t * L + K
equal((P * k**4) * (b * t * W + c33) - (alpha * W * k**3)**2,
      k**4 * first)
equal((alpha * W * r2 * k**2) * (t * d1 * z[0] + q1)
      - (alpha * W * r1 * k**2) * (t * d2 * z[1] + q2),
      alpha * W * k**4 * second)
eliminant = b * W * P * second - L * first
assert not sp.expand(eliminant).has(t)
equal(eliminant.subs(P, 0), L * alpha**2 * W**2 * k**2)

weights = {U: 1, V: 1, r1: 1, r2: 1, k: 1, P: 2, W: 3, t: 3}
scale = sp.Symbol("scale")


def check_degree(polynomial, degree):
    scaled = polynomial.xreplace({x: scale**n * x for x, n in weights.items()})
    equal(scaled, scale**degree * polynomial)


for polynomial, degree in ((L, 2), (K, 5), (first, 8), (second, 5),
                           (eliminant, 10)):
    check_degree(polynomial, degree)
assert 20 - 3 * 3 > 10
# Include a square polar: the last step uses polynomial divisibility.
for polar in ((U - V) * (U + 3*V), (U - V)**2):
    kk = 2 * U + V
    rr = U + V
    ww = rr * polar - V * kk**2
    ell = U * (U + 2*V)
    assert sp.gcd(polar, ww * kk) == 1
    assert sp.gcd(polar, U) == 1
    assert not sp.Poly(ell, U, V).rem(sp.Poly(polar, U, V)).is_zero
print("Verified normalized minors, eliminant degree 10, and 11 distinct required roots.")
