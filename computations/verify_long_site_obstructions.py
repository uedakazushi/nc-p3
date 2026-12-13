"""Long sites. Exact second-layer ideals in the two orthogonal specializations."""

from itertools import combinations, product
import subprocess
import sympy as s


def tr(name):
    a, b, c = s.symbols(name + "0:3")
    return s.Matrix([[a, b], [c, -a]])


x = s.symbols("x:4")
h = [s.Matrix(s.symbols(f"h{i}_0:2")) for i in range(4)]
L = [s.Matrix(2, 2, s.symbols(f"l{i}_0:4")) for i in range(4)]
T = [tr(f"t{i}_") for i in range(4)]
Q = [sum((tr(f"q{i}_{j}_") * h[i][j] for j in range(2)), s.zeros(2)) for i in range(4)]
d = s.symbols("d:4")
base = [*d, *(v for a in L for v in a), *(v for a in T for v in a[:3])]
q = sorted(
    set().union(*(a.free_symbols for a in Q))
    - set().union(*(a.free_symbols for a in h)),
    key=str,
)
e, f, zero = s.eye(2)[:, 0], s.eye(2)[:, 1], s.zeros(2, 1)


def coefficients(polynomial, count):
    p = s.Poly(polynomial, *x, *(v for a in h for v in a))
    return s.Matrix(
        [
            p.coeff_monomial(s.prod(x[i] for i in chosen) * s.prod(normals))
            for chosen in combinations(range(4), 4 - count)
            for normals in product(*(h[k] for k in range(4) if k not in chosen))
        ]
    )


def system(m):
    F, E, B = [], [], []
    for i in range(4):
        j, k = (i + 1) % 4, (i + 2) % 4
        F.append(
            x[i] * x[j] * m[i - 1]
            + x[j] * L[i - 1] * h[i]
            + (x[i] * T[i] + Q[i]) * h[j]
        )
        E.append(
            x[i] * x[j] * m[k] + x[i] * L[j].T * h[j] + (x[j] * T[j] + Q[j]).T * h[i]
        )
        B.append(x[i] * m[j].dot(h[j]) + x[j] * m[i].dot(h[i]) + h[i].dot(L[i] * h[j]))
    S = sum(F[i].dot(F[i + 2]) - E[i].dot(E[i + 2]) for i in range(2))
    S -= sum(d[i] * B[i] * x[i - 1] * x[i - 2] for i in range(4))
    mixed = [
        -B[i] * v * x[(i + 5 - j) % 4]
        for i in range(4)
        for j in (2, 3)
        for v in h[(i + j) % 4]
    ]
    return S, mixed, B


def solve(m):
    S, mixed, B = system(m)
    layer1 = coefficients(S, 1)
    pivots = layer1.jacobian(base).rref()[1]
    dep = [base[i] for i in pivots]
    sol = dict(zip(dep, next(iter(s.linsolve(list(layer1), dep)))))
    assert layer1.subs(sol).expand().is_zero_matrix
    layer2 = coefficients(S, 2)
    J = s.Matrix.hstack(layer2.jacobian(q), *(coefficients(z, 2) for z in mixed))
    N = s.Matrix.hstack(*J.T.nullspace()).T
    forms = (N * layer2.subs(dict.fromkeys(q, 0))).subs(sol).expand()
    return sol, forms, J, (S, mixed, B)


def verify():
    for last, expected in ((f, 3), (zero, 5)):
        sol, forms, J, _ = solve([e, e, f, last])
        vs = [z for z in base if z not in sol]
        assert len(vs) == 25 and len(forms) == expected
        assert J.shape == (24, 40) and J.to_DM().rank() == 24 - expected

        def singular(values):
            return ",".join(str(z).replace("**", "^") for z in values)

        src = f"ring R=0,({singular(vs)}),dp;ideal I={singular(forms)};ideal K=std(I);dim(K);mult(K);quit;"
        proc = subprocess.run(
            ["Singular", "-q"], input=src, text=True, capture_output=True, check=True
        )
        lines = [
            z.strip()
            for z in proc.stdout.splitlines()
            if z.strip() and not z.startswith("//")
        ]
        assert lines == [str(25 - expected), str(2**expected)], proc
        print(
            "PASS over Q:",
            expected,
            "quadrics in 25 variables, dimension and degree",
            lines,
        )

    # Generic computation only. Rank is upper bounded everywhere on sigma != 0
    # by vanishing of minors of a vector bundle morphism.
    t = s.Symbol("t")
    for last, expected in ((t * e, 2), (zero, 4)):
        sol, forms, J, _ = solve([e, e, e, last])
        vs = [z for z in base if z not in sol]
        assert len(vs) == 24 and len(forms) == expected + 1
        H = s.Matrix.hstack(*(s.Matrix(list(s.hessian(z, vs))) for z in forms))
        assert H.to_DM().rank() == expected
        print("PASS generic span in 24 variables:", expected)


if __name__ == "__main__":
    verify()
