"""Check the harmonic septet, its anticanonical equation and elliptic cover."""
import sympy as sp

from plane_harmonic import elliptic, harmonic_points, identify, parameters


def check():
    A,B,C,x,y,z,X,Y,Z,m,n,h,r,s = sp.symbols("A B C x y z X Y Z m n h r s")
    R = A*x**2+B*x*y+C*y**2
    f,g,j = x*(R-A*z**2),y*(R-C*z**2),(C-A)*x*y*z
    assert sp.expand(-x*g+y*f-z*j)==0
    assert sp.expand(f.diff(z)+j.diff(y)-x*z*(C-3*A))==0
    assert sp.expand(-g.diff(z)+j.diff(x)-y*z*(3*C-A))==0
    values = [(0,0,1),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1),(1,r,0),(1,s,0)]
    mat = sp.Matrix([[i*i,i*k,i*l,k*k,k*l,l*l] for i,k,l in values])
    for i,point in enumerate(values):
        frame = {x:point[0],y:point[1],z:point[2],A:r*s,B:-r-s,C:1}
        assert all(sp.expand(p.subs(frame))==0 for p in (f,g,j))
        det = sp.factor(mat.copy().extract([k for k in range(7) if k!=i],range(6)).det())
        assert det!=0
        assert sp.factor(det/(r*s-1) if i==0 else det).is_polynomial(r,s)
        assert {pol for pol,_ in sp.factor_list(det,r,s)[1]} <= {r,s,r-s,r*s-1}
    for sign in (1,-1):
        assert all(sp.expand((f-sign*j).diff(v).subs({x:0,y:1,z:sign}))==0 for v in (x,y,z))
        assert all(sp.expand((g+sign*j).diff(v).subs({x:1,y:0,z:sign}))==0 for v in (x,y,z))
    print("Six-point conic determinants, seven zeros, central condition and marked pencils checked.")

    eq = (y*X-Y)*(C*y*X-A*Y)-(A+B*y+C*y**2)*Z**2
    assert sp.expand(eq.subs({X:f,Y:g,Z:j}).subs(x,1))==0
    disc = ((A+C)*X*Y+B*Z**2)**2-4*A*C*(X**2-Z**2)*(Y**2-Z**2)
    assert sp.expand(sp.discriminant(eq,y)-disc)==0
    quartic = (m*X*Y+n*Z**2)**2-(X**2-Z**2)*(Y**2-Z**2)
    a,d = m**2-1,n**2-1
    assert sp.expand(sp.discriminant(quartic.subs(Z,1),Y)-4*(1-X**2)*(a*X**2-d))==0
    assert sp.expand(quartic.subs({Y:1,Z:1})-(m*X+n)**2)==0
    assert sp.expand(quartic.subs(n,m)-a*(X*Y+Z**2)**2-Z**2*(X+Y)**2)==0
    conic = X*Y+Z**2+h*Z*(X+Y)
    assert sp.expand(sp.hessian(conic,[X,Y,Z]).det())==2*h**2-2
    print("Two eliminations, the rational section, and the diagonal conic pencil checked.")

    v = ((1-r)/(1+r))**2
    legendre = 256*(1-v+v**2)**3/(v**2*(1-v)**2)
    assert sp.cancel(legendre-16*(1+14*r**2+r**4)**3/(r**2*(1-r**2)**4))==0
    assert sp.cancel((1-1/h-1)*(-h))==1
    for u,v in [(2,3),(3,1),(1,-1),(2,-2),(-2,sp.Rational(1,2))]:
        p = parameters(u,v)
        assert identify(harmonic_points(u,v))==p
        el = elliptic(*p)
        if el:
            swap = elliptic(*reversed(p))
            assert swap==(1/el.lam,el.h/el.lam,el.j)
    print("The Legendre formula, both marked choices and the representative incidences checked.")


if __name__=="__main__":
    check()
