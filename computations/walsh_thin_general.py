"""Walsh residual node interpolation and Euler calculation of the pencil."""

from math import comb


def complete_intersection_euler(n, degrees):
    """Integral of the top Chern class for a smooth complete intersection in P^n."""
    d = n - len(degrees)
    if d < 0 or any(a < 1 for a in degrees):
        raise ValueError("expected a nonnegative dimension and positive degrees")
    chern = [comb(n+1, k) for k in range(d+1)]
    degree = 1
    for a in degrees:
        degree *= a
        for k in range(1, d+1):
            chern[k] -= a * chern[k-1]
    return degree * chern[d]


def curve_euler():
    """Hilbert polynomial of the maximal minors of a 4 by 5 matrix on P^3."""
    def hilbert(t):
        return comb(t+3, 3) - 5*comb(t-1, 3) + 4*comb(t-2, 3)

    degree = hilbert(7) - hilbert(6)
    return degree, 2*(hilbert(6)-6*degree)


def jumps():
    open_fourfold = 5 - complete_intersection_euler(4, (2,))
    base = complete_intersection_euler(4, (2, 4)) - 20
    generic = complete_intersection_euler(4, (4,)) + 20
    symmetroid = 4 + curve_euler()[1] - (2 - 2*6)
    other = open_fourfold - (generic - base) - (symmetroid - generic) - 10
    return open_fourfold, base, generic, symmetroid, other


def verify():
    from verify_thin_center_interpolation import verify as interpolate
    interpolate(residual=True)
    assert jumps() == (1, 44, -36, -6, 41)
    print("Euler and remaining critical members", jumps())


if __name__ == "__main__":
    verify()
