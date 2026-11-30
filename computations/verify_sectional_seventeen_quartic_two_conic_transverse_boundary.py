"""Check projected-line base lengths and the weighted polar-pair count."""
from itertools import product
import sympy as sp

def main():
    x,y,z,q=sp.symbols("x y z q")
    assert sp.Matrix([1,x,0]).cross(sp.Matrix([1,0,y]))==sp.Matrix([x*y,-y,-x])
    for left,right in product(((1,1),(2,)),repeat=2):
        assert 2*sum(e*f for e in left for f in right)==8
    # Local intersection with both forms in (x^e,y^f), transverse leading matrix.
    for e,f in product((1,2),repeat=2):
        basis=sp.groebner([x**e+2*y**f,3*x**e-y**f],x,y)
        assert list(basis)==[x**e,y**f]
        assert len([x**i*y**j for i in range(e) for j in range(f)])==e*f
    # Nonzero derivative in the first parameter, even at a ramified other point.
    cover=z*(z-1)**2
    pair=sp.cancel((cover-cover.subs(z,q))/(z-q))
    assert sp.factor(pair.subs(z,0))==(q-1)**2
    assert sp.diff(pair,z).subs({z:0,q:1})!=0
    assert 7+7+3<20 and 8>4
    print("PASS: projection pencil, both pole partitions and ramified local intersection costs")

if __name__=="__main__":
    main()
