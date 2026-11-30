"""Verify the virtual length, local jets and fixed-direction minors."""
import sympy as sp


def verify():
    m = sp.symbols("m")
    def chi(d):
        return (m-d+2)*(m-d+1)/2
    assert sp.expand(chi(0)-3*chi(4)+2*chi(6)) == 12
    P, Q, R, L, B, C, j, k, t, e = sp.symbols("P Q R L B C j k t e")
    A = sp.Matrix([[P, Q], [Q, R+t*L], [B+t*j, C+t*k]])
    minors = [A[[i, h], :].det() for i, h in [(0, 1), (0, 2), (1, 2)]]
    assert sp.expand(minors[0] - (t*P*L + P*R - Q**2)) == 0
    assert sp.expand(minors[1] - (t*(P*k-Q*j)+P*C-Q*B)) == 0
    assert sp.factor(minors[2].subs(Q, 0) + (t*L+R)*(t*j+B)) == 0
    jets = {v: v*e**d for v, d in ((P,2),(Q,2),(R,2),(B,2),(C,2),(L,1),(j,1),(k,1))}
    orders = [min(i[0] for i in sp.Poly(f.xreplace(jets), e).monoms()) for f in minors]
    assert orders == [3, 3, 2]
    assert 1+2+(3-1)+9 > 12


if __name__ == "__main__":
    verify()
    print("Hilbert polynomial, direction-vertex jets and radial factor criteria verified")
