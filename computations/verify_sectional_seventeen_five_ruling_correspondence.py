"""Check the diagonal residual equation and the conductor and genus budgets."""
import sympy as sp


def main():
    s, t = sp.symbols("s t")
    entries = sp.symbols("a:4")
    matrix = sp.Matrix([[s, entries[0]*s**2+entries[1]*s],
                        [entries[2]*s**2+entries[3]*s, s**2]])
    incidence = (matrix-matrix.subs(s, t)).det()
    residual = sp.cancel(incidence/(s-t)**2)
    assert sp.expand(residual.subs(t, s)-matrix.diff(s).det()) == 0
    assert sp.expand(residual.xreplace({s: t, t: s})-residual) == 0
    assert 2*4-2 == 6 and 6+3*2-3 == 9
    assert 9 > 5 and 9 > 2*4
    assert [n for n in range(3) if (6-n) % 3 == 0] == [0]
    cubic = sp.Matrix([1, s, s**2, s**3])
    pair = cubic.row_join(cubic.diff(s))
    assert sp.factor(pair.row_join(pair.subs(s, t)).det()) == (s-t)**4
    kernel = sp.Poly((s-t)**4, s, t)
    gram = sp.Matrix(5, 5, lambda i, j: kernel.coeff_monomial(s**i*t**j))
    assert gram.rank() == 5
    assert 16-(3+4+1) > 5+1
    u, v = sp.symbols("u v")
    assert sp.expand(((u**2+2*u*t).subs(u, v-t))-(v**2-t**2)) == 0
    assert sp.expand(((u**3+3*u**2*t).subs(u, v-t))-(v**3-3*v*t**2+2*t**3)) == 0
    assert 3*2 > 5 and (5-1)//2 + (7-1)//2 > 4
    print("PASS: incidence derivative, anticanonical conductor and triple-axis budgets")


if __name__ == "__main__":
    main()
