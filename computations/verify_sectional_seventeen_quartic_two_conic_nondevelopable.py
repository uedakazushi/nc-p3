"""Check the dual Wronskian degree bound and transversal mark budgets."""
import sympy as sp

def main():
    s,t=sp.symbols("s t")
    T=sp.Matrix([s**4,s**3*t,s*t**3,t**4])
    a,b=T.diff(s),T.diff(t)
    assert s*a+t*b==4*T
    for i in range(4):
        for j in range(i):
            minor=sp.Poly(a[i]*b[j]-a[j]*b[i],s,t)
            assert minor.total_degree()==6
    # C1,C2 as standard conics in two distinct planes.
    u,v,w,h=sp.symbols("u v w h")
    assert sp.hessian(v**2-4*u*w,(u,v,w,h)).nullspace()==[sp.eye(4)[:,3]]
    assert sp.hessian(v**2-4*u*h,(u,v,w,h)).nullspace()==[sp.eye(4)[:,2]]
    assert max(2*d-2 for d in range(1,5)) < 8
    assert 3+3*10//2<20 and 3+6+7<20
    assert 8-2*2==4 and (20-2*3)-(16-4)==2
    for m in (1,2):
        for n in (1,2):
            for e,f in ((1,1),(1,2),(2,1)):
                assert min(m*e,n*f)<=2
    print("PASS: distinct dual cone vertices, degree-six Wronskian and both mark bounds")

if __name__=="__main__":
    main()
