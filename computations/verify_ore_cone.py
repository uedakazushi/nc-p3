"""Symbolic identities for the cone and its resonant boundary."""
import sympy as sp

from ore_cone import cone_profile, ribbon_relations


def check():
    a,b,r,s,u,t,x,y,U,T,X,Y = sp.symbols("a b r s u t x y U T X Y")
    k, l = a/b, (a*b)**2
    q = {(0,1):a, (0,2):1/a, (0,3):1, (1,2):a*b, (1,3):1/b, (2,3):b}
    def triangle(i,j,m):
        return sp.cancel(q[i,j]*q[j,m]/q[i,m])
    faces = (triangle(1,2,3), 1/triangle(0,2,3), triangle(0,1,3), 1/triangle(0,1,2))
    assert all(sp.cancel(i-j) == 0 for i,j in zip(faces,(l/k,k,k,1/(k*l))))
    assert sp.cancel(l/k**2-b**4) == sp.cancel(l*k**2-a**4) == 0
    # The determinant-normalized lift scales vertical/base derivatives by lambda.
    m,n,p,q0,z = sp.symbols("m n p q0 z")
    det = m*q0 - n*p
    psi = (m*z+n)/(p*z+q0)
    assert sp.cancel(b/(p*z+q0)**2/psi.diff(z)-b/det) == 0

    w = (r+s)**2/(r*s)
    legendre = 256*(1-r/s+(r/s)**2)**3 / ((r/s)**2 * (1-r/s)**2)
    assert sp.cancel(legendre-256*(w-3)**3/(w-4)) == 0
    assert cone_profile(2,1,(1,0,1)).j == 1728
    print("Four face values, vertical multiplier, two-torsion and j checked.")

    A,B,C,k,h = sp.symbols("A B C k h")
    G = A*x*X + B*x*Y + C*y*Y
    # The six polynomials are bilinear forms on the two positions.
    def relations(k,h,form):
        return [x*Y-y*X, x*T-t*X, y*T+t*Y,
                x*U-(u+(k-h)*t)*X, y*U+(u-(k+h)*t)*Y,
                t*U-(u+h*t)*T-form]
    d1,d2 = k-2*h,-k-2*h
    assert sp.expand(-(d1+d2)/4-h) == sp.expand((d1-d2)/2-k) == 0
    H,dx,dy = ribbon_relations(3,7)
    assert (dx-H,dy-H) == (3,7)
    picard = [f.subs(Y,-Y) for f in relations(k,h,0)]
    assert sp.expand(picard[0]+x*Y+y*X)==0
    assert all(sp.expand(f.subs({T:t,U:u+h*t,X:x,Y:y}))==0
               for f in [picard[1],picard[2],picard[-1]])
    assert sp.expand(picard[3].subs({X:x,U:u+h*t})+d1*t*x) == 0
    assert sp.expand(picard[4].subs({Y:y,U:u+h*t})+d2*t*y) == 0
    # Scheme intersection with R in both affine charts.
    gx = sp.groebner([f.subs({x:1,X:1,t:0,u:0}) for f in relations(k,h,G)],
                     U,T,Y,y,A,B,C,order="lex")
    gy = sp.groebner([f.subs({y:1,Y:1,t:0,u:0}) for f in relations(k,h,G)],
                     U,T,X,x,A,B,C,order="lex")
    for ideal, target in [(gx,[U,T,Y-y,A+B*y+C*y**2]),
                          (gy,[U,T,X-x,A*x**2+B*x+C])]:
        assert ideal.polys == sp.groebner(target,*ideal.gens,order="lex",domain=ideal.domain).polys
    # In the above comparison also specialize to all ranks without division.
    assert sp.expand(relations(k,h,G)[-1].subs({u:0,t:0,X:x,Y:y})+A*x*x+B*x*y+C*y*y)==0
    print("Two gluing jets and the quadratic divisor on both charts checked.")

    def reduced(f,root):
        return sp.rem(sp.fraction(sp.cancel(f))[0],root**4+1,root)==0
    chart_form = -a*A*x**2+a**3*B*x*y-a**3*C*y**2
    sw = chart_form.xreplace({A:-a**2*C,B:-B,C:a**2*A})
    assert reduced(sw+chart_form.xreplace({x:y,y:x}),a)
    # Outer variables u,t. Scale u,t only at the second position.
    mat = [x*Y-y*X, t*X-x*T/r, t*Y+y*T/r, u*X-r*x*U,
           u*Y+r*y*U, t*U+r**2*u*T-G/r]
    factors = [1,-1,1,-1,1,r]
    for row,mult,target in zip(mat,factors,relations(0,0,G)):
        assert reduced(mult*row.xreplace({U:U/r,T:r*T})-target,r)
    print("Outer exchange and six edge relations modulo the two fourth-root equations checked.")


if __name__ == "__main__":
    check()
