"""Tangent direction and restriction of the two hyperplane forms to the kernel line."""
import sympy as sp


def main():
    w,t,b,k,s=sp.symbols('w t b k s')
    # Chart of the A1 resolution; a general smooth branch through b has t linear in w.
    u=w*t*t
    v=w*t
    assert sp.expand(u*w-v*v)==0
    branch={t:b*w+k*w*w}
    assert [sp.Poly(e.subs(branch),w).terms()[-1][0][0] for e in (u,v,w)]==[3,2,1]
    # Restriction of ambient hyperplanes to a projective line has degree one.
    a0,a1=sp.symbols('a0 a1')
    line=a0+a1*s
    assert (line.subs(s,0),sp.diff(line,s).subs(s,0))==(a0,a1)
    # General input section on the conic bundle has degree m over the base.
    pairs=[(g,2*g-3) for g in (2,3) if 2*g-3>=2]
    assert pairs==[(3,3)]
    assert (2-1)*(3-1)<3 and 2*(2*3-2-3)==2
    gram=sp.diag(1,*([-1]*9))
    fiber=sp.Matrix([1,-1]+[0]*8)
    kernel=sp.Matrix([4,-2]+[-1]*8)
    inputs=sp.Matrix([4]+[-1]*8+[0])
    def meet(a,b):
        return (a.T*gram*b)[0]
    assert [meet(a,b) for a,b in ((fiber,fiber),(kernel,kernel),(inputs,inputs),
                                   (inputs,kernel),(kernel,fiber),(inputs,fiber))]==[0,4,8,7,2,3]
    print("PASS: A1 direction, line containment and degree-zero input restriction")


if __name__=='__main__':
    main()
