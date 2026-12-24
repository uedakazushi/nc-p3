"""Checks for negative_diagonals.tex and negative_small_modular.tex.

Run from the repository root with Python and SymPy. Uses rational function
identities, the actual conic at the two diagonal restrictions, the written
normalization of the cubic, and orbit counts independent of orbit labels.
"""
from collections import Counter
from itertools import product

import sympy as sp

from negative_diagonals import arc, classes, incidence


def zero(*exprs):
    for expr in exprs:
        assert sp.cancel(expr)==0,expr


def transport_and_fibers():
    c,q = sp.symbols("c q", nonzero=True)
    transform = sp.Matrix([[1,c],[c,1]])
    for matrix,k in [(transform,c),(transform.inv(),-c)]:
        zero(matrix[0,0]/matrix[1,0]-1/k,matrix[0,1]/matrix[1,1]-k)
        r,s = k/q**2,1/(k*q**2)
        zero(r*s-q**-4,(r+s)**2/(r*s)-(c+1/c)**2)
    # Independent stabilizers: compare all four oriented triangle pairs.
    for p,n in product([2,-1],[2,0,1]):
        r = sp.sqrt(p)*(sp.sqrt(n)+sp.sqrt(n-1))
        vals = [((-1)**i*r,(-1)**i*p/r) for i in range(4)]
        moves = []
        for shift,sign in product(range(4),[1,-1]):
            if p**sign!=p:
                continue
            for i in range(4):
                a,b = vals[i]
                e,f = vals[(shift+sign*i)%4]
                if sp.simplify(a**sign+b**sign-e-f)!=0:
                    break
            else:
                moves.append((shift,sign))
        assert (0,1) in moves
        # Burnside count from nonzero coefficient positions at vertices.
        def image(m):
            k,s = m
            return {(i,b):((k+s*i)%4,b) for i,b in product(range(4),[0,1])}

        def fixed(move):
            mapping = image(move)
            counts = Counter()
            for a,b in product(range(8), repeat=2):
                if not ({a,b} & {0,1,4}) or (n!=1 and not {a,b}<={0,1,4}):
                    continue
                new = [0,0]
                for i,mask in enumerate((a,b)):
                    for offset,bit in enumerate([1,2,4]):
                        if mask&bit:
                            j,middle = mapping[(i+offset-(offset%2),offset%2)]
                            new[j%2] |= 2 if middle else (1 if j<2 else 4)
                if new==[a,b]:
                    counts[7 in (a,b)] += 1
            return counts

        totals = sum(map(fixed,moves),Counter())
        reps = classes(p,n)
        answer = tuple(totals[key]//len(moves) for key in (False,True))
        assert all(v%len(moves)==0 for v in totals.values())
        assert answer == tuple(sum(t.dimension==i for t in reps) for i in range(2))
        expected = {(2,2):(5,0), (-1,2):(4,0), (2,0):(3,0), (-1,0):(3,0),
                    (2,1):(19,4), (-1,1):(11,2)}
        assert answer == expected[p,n]
        if n==1:
            assert sum(t.integral_nodal for t in reps)==(2 if p==-1 else 4)
            for t in reps:
                assert ('P' in incidence(p,n,t)) == (p==-1 and t.marked_lines<2)
        print("P, N, stabilizer, discrete, multiplicative:",p,n,len(moves),*answer)


def curves():
    t,A,B,C,q,u,v,x,z = sp.symbols('t A B C q u v x z',nonzero=True)
    V,W = sp.Matrix([[u,v],[v,u]]).inv()*sp.Matrix([q*x*z,x*z/q])
    zero((V-W/q**2)*(u**2-v**2)-u*(q-q**-3)*x*z,
         (V-q**2*W)*(u**2-v**2)-v*(q**3-q**-1)*x*z)
    coords = [A*t**3,t**2,t,C]
    X,Y,Z,L = coords
    zero(X*Z-A*Y**2,Y*L-C*Z**2)
    # The two quadrics cut the twisted cubic plus its secant scheme-theoretically.
    X,Y,Z,L = sp.symbols('X Y Z L')
    ring = X,Y,Z,L
    sec = [Y,Z]
    cubic = [X*Z-A*Y**2,Y*L-C*Z**2,X*L-A*C*Y*Z]
    basis = sp.groebner(cubic[:2], *ring, domain=sp.QQ.frac_field(A,C))
    for linear in sec:
        zero(basis.reduce(linear*cubic[2])[1])
    # Both conics at the flat special member of the other pencil.
    k,s = sp.symbols('k s', nonzero=True)
    for x,y,w in [(s,0,A*s**2/k),(0,s,C*s**2/k)]:
        zero(k*w-A*x*x-C*y*y,x*y)
    print("Vertex equations, smoothing quadrics, twisted cubic, secant and conics checked.")


def slopes():
    d,A,B,C,H,l,n,X,Y = sp.symbols("d A B C H l n X Y",nonzero=True)
    D = d**2
    def F(a):
        return -(1+a)*A*X**2-(1+D*a)*B*Y**2/d+l*(1/d+a)*X*Y

    def G(a):
        return -(1/D+a)*H*X**2+(1+a)*C*Y**2/d+n*(a-1/d)*X*Y

    def w(expr):
        p = sp.Poly(expr,X,Y)
        return sp.cancel(p.coeff_monomial(X*Y)**2/
                         (p.coeff_monomial(X**2)*p.coeff_monomial(Y**2)))
    x,y,z,Q = d*A*B*n**2,C*H*l**2/d,(n*l)**2,A*B*C*H
    zero(x*y-Q*z, w(F(1/d))-4*d*(y/Q)/(1+d)**2,
         w(G(-1/d))+4*d*(-x/Q)/(d-1)**2)
    # Doubling a point over u=r on v^2=u(u-1)(u-r^2) gives u=0.
    r = sp.Symbol("r")
    f = X*(X-1)*(X-r**2)
    m2 = f.diff(X).subs(X,r)**2/(4*f.subs(X,r))
    zero(m2+1+r**2-2*r)
    t = sp.Symbol("t")
    for a,b in product([0,2,None],repeat=2):
        Q,x,y,z = arc(t,a,b)
        zero(x*y-Q*z,*(v.subs(t,0) for v in (Q,x,y,z)))
        zero(y/Q-(1/t if a is None else a),-x/Q-(1/t if b is None else b))
    print("Both cross-ratios, order-four points and independent limiting directions checked.")


if __name__ == "__main__":
    transport_and_fibers()
    curves()
    slopes()
