"""Recover the ordinary rotation and the full length via the fourth infinitesimal quotient."""
from itertools import product
import sympy as sp


def rotation():
    # Basis t,y,x,X. Relations are written with -2*x*t in the Ore correction.
    t, y, x, X = range(4)
    I = range(4)
    relations = [{(i,t):1, (t,i):-1} for i in (y,x,X)]
    relations += [
        {(x,y):1, (y,x):-1, (y,t):-1},
        {(X,y):1, (y,X):-1, (y,x):-1},
        {(X,x):1, (x,X):-1, (t,X):4, (x,x):-2, (x,t):2, (y,y):-1},
    ]
    annihilator = sp.Matrix([[r.get(pair, 0) for pair in product(I, repeat=2)]
                              for r in relations]).nullspace()
    assert len(annihilator) == 10
    words = list(product(I, repeat=4))
    system = []
    for j in range(3):
        for a in annihilator:
            for u in product(I, repeat=2):
                system.append([a[4*w[j]+w[j+1]] if w[:j]+w[j+2:] == u else 0
                               for w in words])
    kernel = sp.Matrix(system).nullspace()
    assert len(kernel) == 1
    W = dict(zip(words, kernel[0]))
    N = sp.Matrix([[1,0,5,10], [0,1,0,0], [0,0,1,5], [0,0,0,1]])
    for i,j,k,h in words:
        assert W[i,j,k,h] + sum(N[h,l]*W[l,i,j,k] for l in I) == 0
    print('PASS: one-dimensional fourth intersection and signed rotation over QQ')


def fixed():
    t, x, y = sp.symbols('t x y')
    variables = t, x, y

    def jet(value):
        return sum(c*t**i*x**j*y**k for (i,j,k),c in
                   sp.Poly(value, *variables, domain=sp.QQ).terms() if i+j+k < 4)

    def step(u,v):
        d = 2*u+v**2
        w = jet(1+d+d**2+d**3)
        a = jet((u-4*t-2*u*t+v**2)*w)
        return a, jet(v*(1+a))

    z, w = step(x,y)
    equations = [t*(z-x), t*(w-y), x*w-y*z-y*t]
    for _ in range(3):
        z, w = step(z,w)
    den = 1+5*z+10*t
    equations += [z+5*t-x*den, w-y*den, t-t*den]
    generators = [jet(e) for e in equations]
    generators += [x**i*y**j*t**(4-i-j) for i in range(5) for j in range(5-i)]
    basis = sp.groebner(generators, *variables, domain=sp.QQ)
    target = [11*t-3*x**2-4*y**2, x**3, x*y, y**3]
    assert basis == sp.groebner(target, *variables, domain=sp.QQ)
    assert all(basis.reduce(x**i*y**j*t**(3-i-j))[1] == 0
               for i in range(4) for j in range(4-i))
    print('PASS: quotient modulo m^4 has basis 1,x,y,x^2,y^2 and m^3=0')


def parameters():
    """Polynomial identities with all base parameters indeterminate."""
    X,x,y,t,k,A,B,C,D,u,v,w = sp.symbols("X x y t k A B C D u v w")
    ell, b = A*y+B*t, C*y+D*t
    P = ell*b
    shift = P.diff(y)-k*b
    c = (k-A)/2
    d = A*C*ell-c*P.diff(y)
    e = u*y**2+v*y*t+w*t**2
    # Right-normal form in [x,y]=P for the skew derivation equation.
    lhs = 2*c*P*x+c*P*P.diff(y)+d*P+A*P*x+shift*ell*x
    rhs = P.diff(y)*ell*x+P.diff(y,2)*ell*P/2
    assert sp.expand(lhs-rhs) == 0
    # Plane cubic off its line, normalize t=0, y=1.
    xp = x-A*C
    Xp = X-A*xp
    relation = X*xp-(x+shift)*Xp-c*x*xp-d*xp-e
    expected = (3*A-k)*(C*X-x*xp/2)+u
    assert sp.expand(relation.subs({y:1,t:0})+expected) == 0
    # Local chart at the common point, with x' = x + z.
    z = sp.Symbol("z")
    yp = y+ell*(x+z)
    H = x*yp-y*(x+z)-ell*b.subs(y, yp)
    reduced = (x*ell-y-C*ell**2)*z+ell*(x*x-b-C*ell*x)
    assert sp.expand(H-reduced) == 0
    print("PASS: general derivation identity, plane chart and local residual equation")


if __name__ == '__main__':
    parameters()
    rotation()
    fixed()
