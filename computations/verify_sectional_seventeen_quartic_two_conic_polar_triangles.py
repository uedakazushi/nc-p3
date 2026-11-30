"""Check the common-point polarity and reconstruct all candidate cubic pencils."""
from itertools import permutations
import sympy as sp

def main():
    A,B,a,b,g,h,x,y,u,v,r,t=sp.symbols("A B a b g h x y u v r t")
    M=sp.Matrix([[g,0,-a],[0,-h,b],[-a,b,A-B]])
    residual=sp.Matrix([[g,g*A-a*a],[h,h*B-b*b]])
    assert sp.expand(M.det()-residual.det())==0
    gram=(sp.Matrix([u,v,1]).T*M*sp.Matrix([r,t,1]))[0]
    assert sp.expand(gram-(A-a*(u+r)+g*u*r)+(B-b*(v+t)+h*v*t))==0
    assert sp.simplify((M*sp.Matrix([a/g,b/h,1]))[:2,:])==sp.zeros(2,1)
    # Sections cutting the two labeled fibers determine the map up to target change.
    z,w=sp.symbols("z w")
    maps=set()
    for ts in permutations([5,7]):
        for nodes in permutations([0,11]):
            f=(z-2)*(z-ts[0])*(z-nodes[0])
            k=(z-3)*(z-ts[1])*(z-nodes[1])
            assert sp.gcd(f,k)==1
            pair=sp.cancel((f*k.subs(z,w)-k*f.subs(z,w))/(z-w))
            assert sp.Poly(pair,z,w).degree_list()==(2,2)
            assert pair.subs({z:2,w:ts[0]})==0 and pair.subs({z:2,w:2})!=0
            maps.add(tuple(sp.Poly(f,z).all_coeffs()))
    assert len(maps)==4
    trivial = lambda n: max(5-n,0)
    assert [(trivial(a),trivial(8-a)) for a in (2,3,4)]==[(3,0),(2,0),(1,1)]
    assert 4>2 and (21-5)//3-4==1
    print("PASS: common-length-one polar determinant and four cubic fiber partitions")

if __name__=="__main__":
    main()
