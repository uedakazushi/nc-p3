"""Fixed divisors and exact base-factor candidates on a supplied cubic section."""
import sympy as sp

s,t,x,y=sp.symbols("s t x y")

def coefficients(form,degree):
    poly=sp.Poly(form,s,t)
    return sp.Matrix([poly.coeff_monomial(s**(degree-i)*t**i) for i in range(degree+1)])

def pair_norm(form,residual):
    a,b,c=coefficients(form,2)
    h,j,k=residual
    return sp.expand(a*a*k*k-a*b*k*j+a*c*(j*j-2*h*k)+b*b*h*k-b*c*h*j+c*c*h*h)

def residual_coefficients(p,q):
    swap={s:x,t:y}
    f=sp.cancel((p*q.xreplace(swap)-q*p.xreplace(swap))/(s*y-t*x))
    poly=sp.Poly(f,x,y)
    return [poly.coeff_monomial(m) for m in (x*x,x*y,y*y)]

def fixed_divisor(num,den,residual,cut):
    base=pair_norm(den,residual)
    value=pair_norm(num,residual)
    if cut=="tangent":
        value=sp.expand(pair_norm(num+den,residual)-value-base)
    elif cut!="secant":
        raise ValueError("cut must be tangent or secant")
    return sp.Poly(sp.gcd(value,base),s,t).monic().as_expr()

def fiber_quotient(p,q,divisor):
    """Residual linear form if the quadratic divisor lies in a pencil fiber."""
    matrix=sp.Matrix.hstack(*(coefficients(f,3) for f in (p,q,s*divisor,t*divisor)))
    kernel=matrix.nullspace()
    if not kernel:
        return None
    k=kernel[0]
    return sp.expand(k[2]*s+k[3]*t)

def factor_candidate(p,q,left,right):
    """Assumes the two pair maps satisfy their prescribed projectivity."""
    common=sp.gcd(left,right)
    a,b=sp.cancel(left/common),sp.cancel(right/common)
    degree=sp.Poly(a,s,t).total_degree()
    if degree==0:
        return None
    if degree==1:
        return a,b
    if degree!=2:
        raise ValueError("fixed divisors exceed the quadratic bound")
    l1,l2=fiber_quotient(p,q,b),fiber_quotient(p,q,a)
    if l1 is None or l2 is None:
        return None
    if sp.Matrix.hstack(coefficients(l1*b,3),coefficients(l2*a,3)).rank()<2:
        return None
    return l1,l2

def main():
    p,q=s**3,t**3
    residual=residual_coefficients(p,q)
    assert residual==[t*t,s*t,s*s]
    for form in (s*s+3*s*t+2*t*t,s*t):
        # At c=1, the other parameters satisfy x^2+x+1=0.
        z=sp.symbols("z")
        direct=sp.resultant(z*z+z+1,form.subs({s:z,t:1}),z)
        assert pair_norm(form,residual).subs({s:1,t:1})==direct
    for cut in ("secant","tangent"):
        assert sp.Poly(fixed_divisor(s*s+t*t,s*t,residual,cut),s,t).total_degree()<=2
    assert factor_candidate(p,q,s,s) is None
    assert factor_candidate(p,q,s,t)==(s,t)
    for a,b in [(s*s,t*t),(s*s+s*t+t*t,t*t)]:
        l1,l2=factor_candidate(p,q,a,b)
        assert sp.Matrix.hstack(*(coefficients(f,3) for f in (p,q,l1*b,l2*a))).rank()==2
    assert factor_candidate(p,q,s*t,(s-t)**2) is None
    print("PASS: residual pair norms, pole degrees and cubic fiber completion")
if __name__=="__main__":
    main()
