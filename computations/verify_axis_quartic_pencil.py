"""Exact (8,8) example and recovery of the rational quartic multiplication kernel."""
from finite_rank_recognition import axis, axis_form, recognize, sp


def mul(a, b):
    return sp.Matrix([sum(a[j]*b[i-j] for j in range(len(a)) if 0 <= i-j < len(b))
                      for i in range(len(a)+len(b)-1)])


def quartic_sample():
    a = [[2, -1, 3, 1], [1, 0, 1, 2]]
    d = [mul(f, e) for f in a for e in sp.eye(2).columnspace()]
    pencil = [[2, 1, 0, -2, 0, 2, 5, 3], [1, 1, 1, 0, 3, -2, -1, 1]]
    x = sp.symbols('x')
    for pair in (a, pencil):
        assert sp.resultant(*(sum(c*x**j for j, c in enumerate(p)) for p in pair), x)
        assert any(p[-1] for p in pair)
    z = sp.Matrix.hstack(*(mul(f, w) for w in pencil for f in d)).T.nullspace()
    assert len(z) == 4
    products = [mul(f, g) for f in d for g in d]
    w = sp.Matrix(16, 16, lambda i, j: products[4*(i//4)+j//4].dot(z[j%4][i%4:i%4+9, :]))
    return w, d, pencil


def main():
    w, d, pencil = quartic_sample()
    cut = sp.Matrix(16, 16, lambda i, j: w[4*(i//4)+j//4, 4*(i%4)+j%4])
    assert cut.rank() == 9
    assert axis(w, 0) is not None and axis(w, 1) is None
    t = axis_form(w)
    assert t.rank() == axis_form(w.T).rank() == 8
    mult = sp.Matrix.hstack(*(mul(f, e) for f in d for e in sp.eye(4).columnspace()))
    assert mult.rank() == 8 and mult*t == sp.zeros(8, 16)
    k = sp.Matrix.hstack(*w.T.nullspace())
    assert (mult*k).rank() == (mult*k).row_join(sp.Matrix(pencil).T).rank() == 2
    assert recognize(w) == []
    print('PASS QQ: opposite 9, single axis (8,8), quartic kernel and septic pencil recovered.')


if __name__ == '__main__':
    main()
