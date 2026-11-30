"""Check the cusp length, interpolation and polar basis calculations."""
import sympy as sp


def verify():
    assert all(3+2*s > 6 for s in (2, 3))
    assert [s for s in range(4) if 6+s+2+10 >= 20] == [2, 3]
    t, beta, c, p, q, r = sp.symbols("t beta c p q r")
    linear = sp.Matrix([[0,t*beta],[t*beta,c*t*beta]])
    assert sp.expand(linear.det()+t**2*beta**2) == 0
    change = sp.Matrix([[1,-c/2],[0,1]])
    assert (change.T*linear*change)[1,1] == 0
    assert (change.T*linear*change)[0,1] == t*beta
    assert sorted(part for part in [(3,), (1, 2), (1, 1, 1)]
                  if len(part) > 1 and max(part) >= 2) == [(1, 2)]


if __name__ == "__main__":
    verify()
    print("Cusp rank count, three-sheet length and polar change of frame verified")
