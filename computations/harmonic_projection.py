"""The other forgetful map on primitive Poncelet curves."""
from sympy import totient

from harmonic_modular import invariants


def profile(n):
    """Rows are (half-period, degree, interior cusps, residual branch values)."""
    _, degree, _, _ = invariants(n)
    degree //= 2
    phi = int(totient(n))
    if n % 2:
        return [("-", degree, phi, degree-phi)]
    m = n//2
    extra = int(totient(m))
    if m % 2:
        b = (phi+extra)//2
        counts = [b, b, 0]
    else:
        counts = [phi//2, phi//2, extra]
    return [(t, degree, b, degree-b)
            for t, b in zip(("0", "1", "lambda"), counts)]


if __name__ == "__main__":
    for period in range(3, 13):
        print(period, profile(period))
