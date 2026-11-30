"""Compute traces on the degree-three cover and verify the forced input conic."""
import sympy as sp

def main():
    z,k,w,a,b,n=sp.symbols("z k w a b n",nonzero=True)
    m=b*(a+n)/(2*a)
    V=z*z+m*z+n
    S=z*z+b*z+a
    cubic=z*S-k*V
    norm=sp.Poly(sp.resultant(cubic,z*w-V,z),w).monic()
    E=2*a-b*m+m*m-2*n
    delta=a*a-a*b*m+a*m*m-2*a*n+b*b*n-b*m*n+n*n
    T1=k+2*m-b+a/k
    assert all(sp.cancel(x-y)==0 for x,y in zip(norm.all_coeffs(),[1,-T1,E,-delta/k]))
    assert sp.cancel(sp.resultant(S,V,z)-delta)==0
    v=V/z
    u=delta/S-E/2
    p0=E*E/4-delta*T1/k
    assert sp.cancel((u*u-delta*v/k-p0).subs(k,z*S/V))==0
    assert sp.cancel((-u+delta/(k*v)-E/2).subs(k,z*S/V))==0
    # An admissible endpoint pair in this geometric subfamily.
    ex={a:3,b:1,n:1}
    un,ud=sp.fraction(sp.cancel(u.subs(ex)))
    vn,vd=sp.fraction(sp.cancel(v.subs(ex)))
    assert sp.degree(sp.gcd(ud,vd),z)==0 and sp.discriminant(ud,z)!=0
    assert sp.degree(un,z)<=2 and sp.degree(ud,z)==2
    # The two endpoint maps identify distinct parameters precisely at a nodal pair:
    # their involutions are z -> -1-z and z -> 1/z.
    eq=z*z+z+1
    assert sp.discriminant(eq,z)!=0
    assert sp.rem(((un/ud).subs(z,-1-z)-un/ud).cancel().as_numer_denom()[0],eq,z)==0
    assert sp.cancel((vn/vd).subs(z,1/z)-vn/vd)==0
    print("PASS: all three cubic traces, common conic coordinates and a nodal example")

if __name__=="__main__":
    main()
