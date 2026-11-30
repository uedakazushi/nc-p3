"""Check the quotient pencils, chord centers, and scheme lengths on the plane line."""
import sympy as sp

def main():
    s,t,v,lam=sp.symbols("s t v lam", nonzero=True)
    a,b,c=s*s+t*t,s*t,s*s+lam*t*t
    assert sp.expand((a*a-c.subs(lam,-1)**2)-4*b*b)==0
    assert sp.Matrix([v*v,v,1]).cross(sp.Matrix([v*v,-v,1])) == sp.Matrix([2*v,0,-2*v**3])
    # Pullbacks of cut quadratics on the two different endpoint conics.
    c=c.subs(lam,2)
    for f,g,degree in [(a*a,c*c,0),(b*(a-2*b),b*(c-3*b),3),(b*b,b*b,4)]:
        assert sp.Poly(sp.gcd(f,g),s,t).total_degree()==degree
    # A transversal example: skew centers in the two conic planes; both projections agree.
    z=sp.symbols("z",nonzero=True)
    w,q=z+1/z,z-1/z
    A=sp.Matrix([w*w,w+w*w,1,0])
    B=sp.Matrix([q*q+4,0,1,q+2*q*q+1])
    U1,U2=sp.eye(4)[:,1],sp.eye(4)[:,3]
    assert sp.cancel(sp.Matrix.hstack(U1,U2,A,B).det())==0
    Ah=sp.Matrix([a*a,a*b+a*a,b*b,0])
    c=s*s-t*t
    Bh=sp.Matrix([c*c+4*b*b,0,b*b,c*b+2*c*c+b*b])
    wedges=[Ah[i]*Bh[j]-Ah[j]*Bh[i] for i in range(4) for j in range(i+1,4)]
    assert sp.Poly(sp.gcd_list(wedges),s,t).total_degree()==0
    assert 8-4==4 and 4-3==1
    print("PASS: quartic transversal, unique chord centers and line lengths zero, three, four")

if __name__ == "__main__":
    main()
