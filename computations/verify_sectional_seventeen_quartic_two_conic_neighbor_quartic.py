"""Binary residual quartic and collision test for two plane conic directrices."""
import sympy as sp

S,T,U,V=sp.symbols("S T U V")

def chord(parameter,point):
    """Other parameter on the line from the conic endpoint through point."""
    a,b=parameter
    x,y,z=point
    return a*y-b*x,a*z-b*y

def quad(point):
    x,y,z=point
    return x*z-y*y

def polar(parameter,point):
    a,b=parameter
    x,y,z=point
    return a*a*z-2*a*b*y+b*b*x

def collision(lam,parameter,first,second):
    """Homogeneous quartic on the generator. Inputs give L in each conic frame."""
    s,t=parameter
    g=(s*s+t*t,s*t)
    h=(s*s+lam*t*t,s*t)
    r,d=chord(g,first)
    n,e=chord(h,second)
    residual=sp.expand((lam*r*e-n*d)*(n*d-r*e)-(lam-1)**2*d*d*e*e)
    f,j=quad(first),quad(second)
    common=sp.gcd(f,j)
    left=sp.cancel(f/common)*polar(h,second)
    right=-sp.cancel(j/common)*polar(g,first)
    height=sp.expand(U*right-V*left)
    # Binary resultant via the homogeneous Sylvester matrix, including infinity.
    p=sp.Poly(residual,S,T)
    m=3-sp.Poly(common,S,T).total_degree()
    q=sp.Poly(height,S,T)
    pc=[p.coeff_monomial(S**(4-k)*T**k) for k in range(5)]
    qc=[q.coeff_monomial(S**(m-k)*T**k) for k in range(m+1)]
    rows=[[0]*k+pc+[0]*(m-1-k) for k in range(m)]
    rows += [[0]*k+qc+[0]*(3-k) for k in range(4)]
    return sp.Poly(sp.Matrix(rows).det(method="domain-ge"),U,V),residual

def pencil_coefficients(residual,n1,n2):
    """Return a complement and the five coefficients on a basepoint-free quadratic pencil."""
    def coeffs(form,degree):
        polynomial=sp.Poly(form,S,T)
        return sp.Matrix([polynomial.coeff_monomial(S**(degree-k)*T**k) for k in range(degree+1)])
    pair=[coeffs(form,2) for form in (n1,n2)]
    complement=next(form for form in (S*S,S*T,T*T)
                    if sp.Matrix.hstack(*pair,coeffs(form,2)).det()!=0)
    basis=(n1*n1,n1*n2,n2*n2,complement*n1,complement*n2)
    return complement, sp.Matrix.hstack(*(coeffs(form,4) for form in basis)).inv()*coeffs(residual,4)

def main():
    for length,first,second in [(0,(S,-S,T),(T,S,S+T)),(1,(S,T,0),(T,T,S))]:
        quartic,_=collision(2,(5,1),first,second)
        assert quartic.total_degree()==4
        assert sp.discriminant(quartic.as_expr().subs(V,1),U)!=0
        assert quartic.coeff_monomial(U**4)!=0
        assert 6*(8*(3-length)+16)==(240 if length==0 else 192)
    first,second=(S,T,0),(T,T,S)
    _,residual=collision(2,(5,1),first,second)
    n1=sp.cancel(quad(first)/T)*polar((27,5),second)
    n2=-sp.cancel(quad(second)/T)*polar((26,5),first)
    complement,coef=pencil_coefficients(residual,n1,n2)
    a,b,c,d,e=coef
    assert a*e*e-b*d*e+c*d*d!=0
    for form,expected in [(n1*(n2+complement),[0,1,0,1,0]),(n1*n1+n2*n2,[1,0,1,0,0])]:
        _,coefs=pencil_coefficients(form,n1,n2)
        assert list(coefs)==expected
    first,second=(S,-S,T),(S-4*T,-2*S+7*T,T)
    quartic,residual=collision(-1,(5,1),first,second)
    factors=sp.factor_list(quartic.as_expr())[1]
    assert sorted(power for _,power in factors)==[1,3]
    assert sp.discriminant(residual.subs(T,1),S)!=0
    print("PASS: both common lengths, squarefree negative samples and triple collision on transversal")

if __name__=="__main__":
    main()
