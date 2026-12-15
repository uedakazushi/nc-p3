"""The return coefficient and the second layer of a long marked site, over Q."""

from itertools import combinations
import subprocess
from verify_long_site_projections import third
from verify_long_site_obstructions import (
    s,
    solve,
    e,
    f,
    zero,
    L,
    T,
    d,
    base,
    q,
    coefficients,
)


def hessians(forms, variables):
    return s.Matrix.hstack(*(s.Matrix(list(s.hessian(g, variables))) for g in forms))


def closed_case(m):
    sol, forms, J, (S, _, _) = solve(m)
    h = []
    for i in range(4):
        j, k = (i + 1) % 4, (i + 2) % 4
        a, b, c, w = [m[(i + t) % 4] for t in range(4)]
        # Third coefficients, using the local parameter of the respective position.
        left = -d[k] * c + L[j].T * w + T[j].T * c
        right = d[k] * w + L[i - 1] * c + T[i] * w
        expr = -b.dot(w) * d[k] + a.dot(left) + b.dot(right) + c.dot(L[i] * w)
        h.append(expr.subs(sol).expand())
    assert all(g == h[0] for g in h)
    eta, rho = sum(d).subs(sol).expand(), h[0]
    variables = [v for v in base if v not in sol]
    assert len(variables) == 25 and s.Matrix([eta, rho]).jacobian(variables).rank() == 2
    H = hessians(forms, variables)
    coeff = s.linsolve((H, hessians([eta * rho], variables)))
    assert coeff != s.EmptySet and H.rank() == len(forms)
    assert (forms.dot(s.Matrix(next(iter(coeff)))) - eta * rho).expand() == 0
    # Sum of the u_i,v_i contributions to the coefficient of degree three.
    # The mixed-column order is v_0,u_0,...,v_3,u_3 (two entries each).
    row = [0] * 24 + [
        value for i in range(4) for j in (0, 1) for value in m[(i + j) % 4]
    ]
    dual = s.Matrix(next(iter(s.linsolve((J.T, s.Matrix(row))))))
    dual = dual.subs(dict.fromkeys(dual.free_symbols, 0))
    assert J.T * dual == s.Matrix(row)
    g = dual.dot(coefficients(S, 2).subs(dict.fromkeys(q, 0)).subs(sol))
    pivot = next(v for v in variables if v in eta.free_symbols)
    sub = {pivot: s.solve(eta, pivot)[0]}
    assert (
        s.linsolve(
            (hessians(forms.subs(sub), variables), hessians([g.subs(sub)], variables))
        )
        != s.EmptySet
    )
    active, _, Y = third(m)
    drop = dict.fromkeys([v for v in variables if v not in active], 0)
    a = active
    if m[2] == e:
        pair = a[1] - a[3], a[0] - a[1] - a[3] + a[14]
    elif m[3] == f:
        pair = (
            a[1] - a[2] + a[5] + 2 * a[8],
            3 * a[7] + 2 * a[9] - a[13] - a[14] + 2 * a[15],
        )
    else:
        pair = -a[3] + a[5] - 2 * a[11], 2 * a[12] - a[14]
    assert (eta.subs(drop), rho.subs(drop)) == pair
    expected = (0, 0, 1) if m[2] == e else (
        (-1, -1, -1) if m[3] == f else (0, 0, -1, 0, -1)
    )
    assert tuple(next(iter(coeff))) == expected
    if m[2] == f:
        values = (
            [3, -272, -225, 9, -175, 13, 15, 2, 17, 3, 19, 21, 23, 21, 5, 7]
            if m[3] == f else
            ["11093/147", "-514/7", 2, "19619/126", "-82/49", "24407/126",
             13, 3, 15, 5, 17, 19, 7, 11, 14]
        )
        assert len(values) == len(active)
        point = dict(zip(active, map(s.Rational, values)))
        point.update(drop)
        assert forms.xreplace(point).is_zero_matrix
        assert eta.xreplace(point) == rho.xreplace(point) == 0
        if m[3] == zero:
            assert point[L[3][1, 1]] != 0
        assert Y.xreplace(point).to_DM().rank() == 15
        print("PASS on the intersection: third rank 15")
    print("PASS common fourth term and product:", coeff)
    return variables, forms, eta, rho, sol


def pencil():
    var, forms, eta, rho, sol = closed_case([e, e, f, f])
    for linear in (eta, rho):
        pivot = next(v for v in var if v in linear.free_symbols)
        vals = forms.subs(pivot, s.solve(linear, pivot)[0])
        idx = hessians(vals, var).rref()[1]
        assert len(idx) == 2
        A, B = [s.hessian(vals[i], var) for i in idx]
        support = A.col_join(B).rref()[1]
        assert len(support) == 11
        A, B = [G.extract(support, support) for G in (A, B)]
        t = s.Symbol("t")
        C = A + t * B
        assert B.rank() == C.to_DM().rank() == 8
        g = s.Integer(0)
        for jj in combinations(range(11), 8):
            g = s.gcd(g, C.extract(jj, jj).to_DM().det().as_expr())
            if g == 1:
                break
        assert g != 0 and not g.free_symbols
        print("PASS all pencil ranks 8")


def three():
    var, forms, eta, rho, sol = closed_case([e, e, f, zero])
    h = s.Matrix.vstack(
        *[s.hessian(g, var) for g in forms], s.Matrix([eta, rho]).jacobian(var)
    )
    active = h.rref()[1]
    assert len(active) == 15
    others = dict.fromkeys([v for i, v in enumerate(var) if i not in active], 0)
    names = [var[i] for i in active]

    def sing(expr):
        return ",".join(str(g).replace("**", "^") for g in expr)

    assert rho == 2 * T[1][1, 0] - T[3][0, 1]
    alpha = [(L[2].T * e)[i].subs(sol).expand() for i in range(2)]
    assert alpha == [T[1][1, 0] - T[3][0, 1], L[3][1, 1]]
    assert all(v in names for v in s.symbols("t1_2 t3_1 l3_3"))
    cuts = s.Matrix([T[1][1, 0], T[3][0, 1], L[3][1, 1]]).jacobian(var)
    assert h.col_join(cuts).rank() == h.rank()
    assert names == list(s.symbols(
        "l0_1 l0_2 l1_2 l2_2 l2_3 l3_0 l3_2 l3_3 t0_0 t0_1 t0_2 t1_0 t1_2 t2_2 t3_1"
    ))
    src = [
        f"ring R=0,({sing(names)}),dp;",
        "option(redSB);",
        f"ideal I={sing(forms.subs(others))};",
        f"ideal D={sing([eta.subs(others)])};",
        "ideal A=I+ideal(t3_1,t1_2,l3_3);ideal J=I+ideal(2*t1_2-t3_1);",
        "ideal B=std(quotient(J,A));ideal H=std(I+D);",
        "ideal M=std(A+B);ideal K=std(A+D);ideal L=std(B+D);ideal T=std(M+D);",
        "size(reduce(intersect(A,B),std(J)));",
        "size(reduce(intersect(H,J),std(I)));",
    ]
    expected = ["0", "0"]
    for key, n, deg, gens, singdim in [
        ("H", 10, 16, 5, 7),
        ("A", 10, 4, 5, 7),
        ("B", 10, 12, 6, 7),
        ("K", 9, 4, 6, 6),
        ("L", 9, 12, 7, 6),
        ("M", 9, 8, 6, 7),
        ("T", 8, 8, 7, 6),
    ]:
        src += [
            f"ideal V{key}=minbase(std({key}));",
            f"dim(std({key}));mult(std({key}));ncols(V{key});",
            f"dim(std({key}+minor(jacob(V{key}),{15-n})));",
        ]
        expected += [str(k) for k in (n, deg, gens, singdim)]
    src += ["resolution BB=mres(B,0);ncols(betti(BB));quit;"]
    expected += ["6"]
    proc = subprocess.run(
        ["Singular", "-q"],
        input="\n".join(src),
        text=True,
        capture_output=True,
        check=True,
    )
    out = [
        z.strip()
        for z in proc.stdout.splitlines()
        if z.strip() and not z.startswith("//")
    ]
    assert out == expected, (out, expected)
    print("PASS over Q: three components and intersections", out)


if __name__ == "__main__":
    closed_case([e, e, e, -e])
    pencil()
    three()
