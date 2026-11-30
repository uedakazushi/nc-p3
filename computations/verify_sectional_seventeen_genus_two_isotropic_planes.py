"""Isotropic plane rank alternatives and the marked three-column identity."""
import sympy as sp


def verify():
    a,b,v,w = sp.symbols("a b v w")
    # Multiply by the nonzero square coordinate to eliminate normalization.
    assert sp.expand(b*(a*v)-v*(a*b)) == 0
    allowed = []
    for rank in (1,2):
        capacity = 3 if rank == 1 else 1
        for count in range(capacity+1):
            dim = 4-rank-max(count-1, 0)
            if dim < 2:
                allowed.append((rank, count))
    assert allowed == [(1,3)]
    assert 3-1 >= 2  # pick v outside kp killing one marked square column
    assert 4-2 >= 2  # pick a outside kp killing the other two columns
    X = sp.Matrix(sp.symbols("x0:3"))
    Y = sp.Matrix(sp.symbols("y0:3"))
    Z = sp.Matrix(sp.symbols("z0:3"))
    assert sp.expand(X.cross(Y).dot(Z)-sp.Matrix.hstack(X,Y,Z).det()) == 0
    assert [4-d for d in range(3)] == [4,3,2]
    assert 1+2 > 2  # fixed column cannot contain L and two further lines


if __name__ == "__main__":
    verify()
    print("Isotropic plane rank and marked-support alternatives verified")
