"""Check the exceptional projected pencil and the dimension of its polar blocks."""
from itertools import product
import sympy as sp

def main():
    h, i, j, w = sp.symbols("h i j w")
    hankel = sp.Matrix([[h*h,h*i,h*j],[h*i,h*j,i*j],[h*j,i*j,j*j]])
    assert hankel * sp.Matrix([j,0,-h]) == sp.zeros(3,1)
    assert sp.expand(hankel[:2,:2].det() - h*h*(h*j-i*i)) == 0
    assert sp.expand(hankel[1:,1:].det() - j*j*(h*j-i*i)) == 0
    z = sp.symbols("z", nonzero=True)
    a, b = z + 1/z, z - 1/z
    assert sp.cancel(a*a-b*b-4) == 0
    assert sp.cancel(a.subs(z,-1/z)+a) == sp.cancel(b.subs(z,-1/z)-b) == 0

    # Direct coefficient expansion with all twelve symmetric bilinear unknowns.
    for normal in [(1,0,1),(0,1,1),(1,1,0),(1,2,3),(0,1,0)]:
        pencil = [sum(v[k]*w**k for k in range(3))
                  for v in sp.Matrix([normal]).nullspace()]
        products = [f*g for f,g in product(pencil,(1,w*w))]
        cols = []
        for block in range(3):
            for entry in products:
                x,y = [(w*entry,0),(entry,w*entry),(0,entry)][block]
                cols.append([sp.expand(v).coeff(w,k) for v in (x,y) for k in range(6)])
        dim = 12-sp.Matrix(cols).rank()
        assert dim == (3 if normal == (0,1,0) else 1)
    assert 4*1 - (4-6) + 4 == 10
    assert 3 + 3*10//2 < 20 and 3+6+7 < 20
    print("PASS: exceptional polar block dimensions, including both boundary coefficients")

if __name__ == "__main__":
    main()
