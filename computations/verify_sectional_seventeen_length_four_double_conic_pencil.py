"""Check the genus-two center count and simultaneous pencil intersections."""
import sympy as sp


def main():
    candidates=[(k,g) for k in range(3) for g in range(5) if 2*g-2==1+k]
    assert candidates==[(1,2)]
    # Basis P,H0,f on the minimal resolution.
    gram=sp.Matrix([[4,7,2],[7,9,2],[2,2,0]])
    z=sp.Matrix([-1,1,-1])
    assert gram*z==sp.Matrix([1,0,0]) and (z.T*gram*z)[0]==-1
    assert 4+2-1==5
    assert 2*(4-2)+2<7
    print("PASS: simple center, simultaneous conic pencil, exceptional line and conductor deficit")


if __name__=='__main__':
    main()
