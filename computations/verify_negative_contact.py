"""Exact checks of the contact surface, Cremona examples and resonant limits."""
from functools import lru_cache
from itertools import product

import sympy as sp

from negative_contact import local_class, resonant_arc


def vanish(*terms):
    for term in terms:
        assert sp.cancel(term)==0,term


def slopes():
    s,t,m,u,v,n = sp.symbols("s t m u v n",nonzero=True)
    r = (1+m)/(1-m)
    h = (r+1/r)**2/4
    # Evaluate the alternating inverse on the radial vector and the
    # tangent vector to the contact characteristic.
    point = sp.Matrix([1,-s*t,s,t])
    tangent = point.diff(s)*s+r*t*point.diff(t)
    block = sp.Matrix([[0,1],[-1,0]])
    form = sp.diag(block,block/m)
    vanish(point.dot(form*tangent),h-((1+m*m)/(m*m-1))**2,
           r*r.subs(m,-m)-1,r.subs(m,-(u+v)/(u-v))+v/u)
    # Both divisors and the chain in the common coordinates.
    a,b,c,d = sp.symbols("a b c d")
    A,H,X,Y = b*d,a*c,a*d,b*c
    x,y,z,w = -2*H+X,-2*H-X,A+2*Y,A-2*Y
    vanish(A*H-X*Y,x*y-a**2*(4*c**2-d**2),x*z+y*w)
    # For the entire series of inequivalent but conjugate pairs.
    l = -2-1/(n*(n+1)-1)
    z = sp.Symbol("z")
    transform = ((n+1)*z+n)/(z+1)
    other = transform.subs(z,1/z)
    f = sp.Poly(z**2-l*z+1,z,domain=sp.QQ.frac_field(n))
    for expr in [transform*other-1,transform+other-2*n-1]:
        numerator = sp.together(expr).as_numer_denom()[0]
        assert sp.Poly(numerator,z,domain=f.domain).rem(f).is_zero
    print("Contact direction, harmonic chain and full Cremona series checked.")


@lru_cache(None)
def conjugator(p,f,s,t):
    """Direct linear matrix equations, without using the period test."""
    def matrix(k):
        a,b,c = k
        return sp.Matrix([[b,-2*a],[2*c,-b]])
    P,F = matrix(p),matrix(f)
    variables = sp.symbols("z:4")
    M = sp.Matrix(2,2,variables)
    equations = list(M*P-s*P*M)+list(M*F-t*F*M)
    basis = sp.linear_eq_to_matrix(equations,variables)[0].nullspace()
    if not basis:
        return False
    # A quadratic vanishes identically iff it vanishes on the basis and pair sums.
    return any(sp.Matrix(2,2,u+v).det()!=0 for u,v in product(basis,repeat=2))


def periods():
    examples = [(0,0,0),(0,0,1),(1,0,0),(0,1,0),(1,0,1),
                (0,1,1),(1,2,1),(1,1,2),(1,0,-1)]
    e = (0,1,0)
    n = 0
    for p,f,g in product(examples,repeat=3):
        one = any(conjugator(p,f,s,-t) and conjugator(e,g,s,t)
                  for s,t in product([-1,1],repeat=2))
        assert (local_class(p,f,g).period==1)==one,(p,f,g)
        n += 1
    print(n,"independent period comparisons checked.")


def limits():
    t = sp.Symbol("t")
    for i,j in product(range(2),repeat=2):
        # Use the representatives over the resonance. For a W family,
        # include its zero as well as nonzero parameter samples below.
        discrete = [(c,b,d,x,y) for c,x in product(range(i+1),range(j+1))
                    for b,d,y in [(0,1,0),(1,0,0),(0,0,0),(0,0,1)]]
        w = [(0,0,1,x,1) for x in range(j+1)]
        examples = discrete+w
        if i:
            examples += [(a,0,1,x,1) for x in range(j+1) for a in (1,2,-1)]
        for initial in examples:
            P,F,G = resonant_arc(t,i,j,*initial)
            c,b,d,x,y = P[2],F[1],F[2],G[0],G[1]
            vanish(b*b*y*y-t**4)
            assert bool(c)==bool(i) and bool(x)==bool(j)
            def evaluate(value):
                return tuple(tuple(sp.sympify(z).subs(t,value) for z in row)
                             for row in [P,F,G])
            c0,b0,d0,x0,y0 = initial
            assert evaluate(0)==((0,0,c0),(0,b0,d0),(x0,y0,0))
            a,z = local_class(*evaluate(1)),local_class(*evaluate(0))
            assert a.period==1+i*j and not a.resonant
            assert z.period==1+int(bool(c0*d0*y0)) and z.resonant
        print("i j, points, affine lines:",i,j,len(discrete)+(1-i)*len(w),i*len(w))


if __name__=="__main__":
    slopes()
    periods()
    limits()
