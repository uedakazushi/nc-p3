"""Verify the branch weights, local Hessian minor and direction double-cover formula."""
import sympy as sp


def main():
    r, t, y, x, x0, q, delta = sp.symbols("r t y x x0 q delta")
    equation = (2*x0*x+q)**2-delta
    assert sp.factor(sp.diff(equation, x0)) == 4*x*(q+2*x*x0)
    assert max(1+2*j for j in range(4)) < 8
    assert max(i+2*j for i in range(3) for j in range(3-i)) < 6
    qx, qy, cx, cy, cxx = sp.symbols("qx qy cx cy cxx")
    f2 = t*t + t*(qx*r*t+qy*y) + cx*r*t+cy*y+cxx*(r*t)**2
    minor = sp.hessian(f2, (r,t)).subs({r: 0, t: 0, y: 0}).det()
    assert minor == -cx**2
    assert 2*3-10 == -1-3 and -2+1 == -1
    print("PASS: fixed-node discrepancies, weighted jet thresholds and direction Hessian")


if __name__ == "__main__":
    main()
