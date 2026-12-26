"""Exact identities and the finite allocation check for sections/octad_{trace,quartic}."""
from itertools import product
import sympy as sp


def pencil():
    """Check the normalized pencil, the orientation of the node and the coordinate change."""
    a, b = 2, -2
    c, d, h, alpha, beta, t = sp.symbols("c d h alpha beta t")
    gram = sp.eye(5).elementary_row_op("n<->m", row1=0, row2=2)
    operator = sp.Matrix([[0, c, h, alpha, beta], [1, d, c, 0, 0], [0, 1, 0, 0, 0],
                          [0, 0, alpha, a, 0], [0, 0, beta, 0, b]])
    assert gram * operator == operator.T * gram
    p, w, q, e, f = sp.eye(5).columnspace()
    assert operator * p == w
    assert operator * w - d*w - c*p == q
    expected = ((t-a)*(t-b)*(t**3-d*t**2-2*c*t-h)
                -alpha**2*(t-b)-beta**2*(t-a))
    polynomial = operator.charpoly(t).as_expr()
    assert sp.expand(expected - polynomial) == 0
    s = sp.I*(a-b)*alpha*beta
    assert sp.expand(polynomial.subs(t, a)*polynomial.subs(t, b) - s**2) == 0
    reversal = sp.Matrix.hstack(p, -w, q, f, -e)
    assert reversal.T * gram * reversal == gram
    branch = e + sp.I*f
    assert (branch.T * gram * branch)[0] == 0
    assert reversal * branch == -sp.I * branch
    changed = -reversal.inv() * operator * reversal
    assert changed[0, 3:5] == sp.Matrix([[-beta, alpha]])
    assert changed[3:5, 3:5] == sp.diag(a, b)
    assert sp.expand(changed.charpoly(t).as_expr() + polynomial.subs(t, -t)) == 0
    return polynomial


def partitions(n, bound):
    if not n:
        yield ()
    for k in range(1, min(n, bound) + 1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def allocate(n, m, special, ordinary):
    """Can m-th roots modulo inversion be assigned to slots of sizes n-2 and 2?"""
    for sign in (1, -1):  # extend the character in both ways
        sigma = -1 if m % 2 == 0 else 1  # gamma=exp(pi*i/m), negatable for odd m
        rows = []
        for value, count in zip((sign, -sign), special):
            # Enumerate roots as exponents in Z/(2m). Inversion is negation.
            def capacity(v):
                return len({min(j, -j % (2*m))
                            for j in range(2*m) if (-1)**j == v})
            left, right = capacity(sigma*value), capacity(value)
            rows.append(range(max(0, count-right), min(left, count)+1))
        for count in ordinary:
            rows.append(range(max(0, count-m), min(count, m)+1))
        if any(sum(split) == n-2 for split in product(*rows)):
            return True
    return False


def check_table(n):
    cases = 0
    # Orders >= 2n have capacity >= n on each side at every value.
    for m in range(2, 2*n + 1):
        for plus in range(n+1):
            for minus in range(n-plus+1):
                for ordinary in partitions(n-plus-minus, n):
                    expected = max(plus, minus) <= m+1 and max(ordinary, default=0) <= 2*m
                    assert allocate(n, m, (plus, minus), ordinary) == expected, (
                        n, m, plus, minus, ordinary)
                    cases += 1
    return cases


if __name__ == "__main__":
    print("normalized determinant:", pencil())
    for degree in (4, 5):
        print("degree", degree, "allocation cases", check_table(degree))
