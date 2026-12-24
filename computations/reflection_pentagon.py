"""Cyclic K3 covers and the genus-two quotient of the trigonal fibers."""

from functools import cache

from sympy import (Matrix, Rational, binomial, cancel, diag, discriminant, eye,
                   factor, symbols, zeros)

X, Y, a = symbols("X Y alpha")
v, t, b = symbols("v t beta")
sextic = 5*X**6-4*a*X**5*Y+10*X**3*Y**3+Y**6


def transvectant(f, g, k):
    """No factorial prefactor."""
    return factor(sum((-1)**i*binomial(k, i)*f.diff(X, k-i).diff(Y, i)
                      * g.diff(Y, k-i).diff(X, i) for i in range(k+1)))


@cache
def invariants(f):
    i2 = transvectant(f, f, 6)
    q = transvectant(f, f, 4)
    i6 = transvectant(transvectant(q, q, 2), q, 4)
    i10 = factor(discriminant(f.subs(Y, 1), X))
    return i2, i6, i10


def parameter(f):
    i2, i6, _ = invariants(f)
    if i2 == 0:
        raise ValueError("the finite chart requires I2 nonzero")
    return cancel((-Rational(125, 288)*i6/i2**3-343)/32)


def quotient_relations():
    """Check involution, quotient, and hyperelliptic equations in the function field."""
    trigonal = X**3-v**10-a*X*v**5-v**5
    inverse = trigonal.subs({v: 1/v, X: X/v**5}, simultaneous=True)
    u = v+1/v
    q = (v**5+1)/X
    r = cancel(q/(u*u-u-1))
    z = 2*r**3*u-r**3-1
    # Replace alpha using the cubic, keeping X and v independent.
    alpha = (X**3-v**10-v**5)/(X*v**5)
    return (cancel(inverse*v**15-trigonal),
            cancel(q**2*(q+alpha)-(u+2)*(u**2-u-1)**2),
            cancel(z*z-sextic.subs({X: r, Y: 1, a: alpha}, simultaneous=True)))


def critical_value():
    c = (1+b*t)**3/t**4
    return factor(c.diff(t)), factor(c.subs(t, -4/b))


def radical_data():
    """Test the exceptional 3-part on the lattice L for A5^3 + A1."""
    root = -2*eye(5)
    for i in range(4):
        root[i, i+1] = root[i+1, i] = 1
    m = diag(4, root, root, root, -2)
    w = -m.inv()
    h = eye(17)[:, 0]
    half = h/2-sum((w[:, j] for j in (3, 8, 13, 16)), zeros(17, 1))
    extra = w[:, 2]+w[:, 7]+w[:, 12]
    # Pairings with all generators of the index six overlattice.
    lift = w[:, 2]-w[:, 7]
    tests = (lift.T*m*Matrix.hstack(eye(17), half, extra))
    assert all(z.is_Integer for z in tests)
    assert all(z.is_Integer for z in 3*lift)
    # The common residue is represented on the vertices left after
    # deleting the 3rd vertex of every A5 and the inactive A1.
    residue = [int(z % 3) for z in 3*lift]
    assert all(residue[j] == 0 for j in [0, 3, 8, 13, 16])
    assert not any(all(z.is_Integer for z in lift-i*half-j*extra)
                   for i in range(2) for j in range(3))
    return abs(m.det())/36, (lift.T*m*lift)[0], residue


if __name__ == "__main__":
    print("Radical", radical_data())
    print("Dihedral quotient", quotient_relations())
    print("Sextic invariants", *invariants(sextic))
    print("Recovered c", parameter(sextic))
    print("At c=27", factor(sextic.subs({Y: 1, a: 3})))
    print("Derivative and branch value", *critical_value())
