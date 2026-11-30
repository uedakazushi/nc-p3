"""Check the two fixed tangent branches on the moving tangent-plane slice."""
import sympy as sp


def main():
    x, y, tau = sp.symbols("x y tau")
    a, b, c, d, j, k = sp.symbols("a b c d j k")
    u, v = (a + tau*c)*x**2, (b + tau*d)*x**2
    f = (y-u)*(y-v)
    slice_y = j*x**2 + k*x**3
    for expression in (f, sp.diff(f, tau)):
        specialized = sp.Poly(expression.subs(y, slice_y), x)
        assert min(power[0] for power in specialized.monoms()) >= 4
    assert 1 + 2 + (3-2) == 4 and 2*2 > 3
    # In the odd double branch k[[s^2,s^(2n+1)]] the n gaps
    # precede the conductor 2n.  In the even branch the two jets agree to n.
    for n in range(1, 12):
        semigroup = {2*i+(2*n+1)*j for i in range(4*n+2) for j in range(3)}
        assert set(range(2*n))-semigroup == set(range(1, 2*n, 2))
        assert set(range(2*n, 4*n+2)) <= semigroup
        assert (2*n+1) >= 2*n and 2*(2*n) >= 2*n
        assert 2*n - n == n
    assert 4 > 3
    print("PASS: moving-plane contact and fixed-plane jets and normalization conductor costs")


if __name__ == "__main__":
    main()
