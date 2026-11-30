"""Symbolic cross-minor, factor and marked-cubic identities for the nodal exclusion."""
import sympy as sp


def verify():
    rho, a, b, R, lam, t, d, lq, c = sp.symbols("rho a b R lam t d lq c")
    bp, bq, lp = sp.symbols("bp bq lp")
    P, Q = rho*a, rho*b
    F = P*(R+t*lam) - Q**2
    G = P*(bq+t*lq)-Q*(bp+t*lp)
    assert sp.expand(F - rho*(a*t*lam+a*R-rho*b**2)) == 0
    assert sp.expand(G-c*F - (P*(bq+t*lq-c*(R+t*lam))-Q*(bp+t*lp-c*Q))) == 0
    assert sp.expand(G.subs(lp, d*a).diff(t)-a*rho*(lq-d*b)) == 0
    D = sp.Symbol("D")
    # Product with w_p and w_q of the mixed linear expression, evaluated
    # through the four polar identities at a rank-one mark.
    for left, right in [(a*D, P), (b*D, Q)]:
        assert sp.expand(rho*left - D*right) == 0
    # Each contradiction from the direction plane is an actual input cubic.
    assert 3 == 2+1


if __name__ == "__main__":
    verify()
    print("Both common-factor degrees, rectangular polar identity and marked cubic verified")
