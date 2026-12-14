"""All 54 rank-two pencil charts, using only exact equations over Q(i).
a denotes u**2.  Z, beta, gamma use the entries b0,...,b13 in row order.
"""

from itertools import product, combinations
import subprocess
from sympy import Matrix, symbols

x, y, z, t, r, a = symbols("x y z t r a")
o = (0, 0)
e = (1, 0)
f = (0, 1)


def gen(kind, full=True):
    v = e
    w = f if full else e
    if kind == "D":
        return [(v, o), (o, w)], [(v, o), (o, w)]
    if kind == "X":
        return [(v, o), (o, w)], [(o, w), (v, o)]
    v = f if full else (r, 0)
    w = e
    return [(v, w), ((t, 0), o)], [(v, (t**2, 0)), (w, o)]


def system(R, L, P, k):
    z = symbols("b0:14")
    Z = Matrix(4, 2, [*z[: k * 2], 0, 0, *z[k * 2 : 6]])

    def row(i, j, n, l, F, idx):
        return (
            sum(Z[i * 2 + j, h] * F[h][l][n] for h in range(2))
            + P[i * 2 + j] * z[idx + 2 * l + n]
        )

    E = [
        row(i, j, k, l, L, 6) + a * row(j, k, i, l, R, 10)
        for i, j, k, l in product(range(2), repeat=4)
    ]
    return Matrix(E).jacobian(z)


def charts(k, f, c):
    if f:
        return ["0"] if not (k == "X" and c) else ["x"]
    if k == "L":
        return [
            p + "," + q
            for p in ["r", "r-1,t^2+t+1"]
            for q in (["x", "z+1,x-1"] if c else ["y"])
        ]
    return ["x", "z+1,x-1"] if c else ["y"]


def singular(v):
    return ",".join(str(i).replace("**", "^") for i in v)


def outcome(k, f, c, j, m):
    if m:
        return "1"
    if k == "L" and not f:
        if j == 4 and c:
            # For U0, no two different V0 counts occur. For U1, the count is one.
            groups = [["b1"], ["b3", "b6"], ["b5", "b7"]]
            return "b8," + ",".join(
                a + "*" + b
                for u, v in combinations(groups, 2)
                for a, b in product(u, v)
            )
        if j in (0, 2):
            return "b1,b3,b5,b6,b7"
    if k in "DX" and not f and c and j == 4:
        return "b0,b1,b2,b3,b6,b8"
    if (k, f, c, j) == ("X", 1, 1, 0):
        return "z^2+1,b1+a,b2,b3,b4-a*b7,b5+b7,b6,b7-a*z*b11,b8-z,b9,b10,b12-a,b13"
    return "1"


def check(k, f, c, j, m, conditions):
    P = [(x, y, z, 1), (x, 1, z, 0)][c]
    M = system(*gen(k, f), P, [3, 1][c])
    names = singular(symbols("b0:14"))
    extra = ",t" + ("" if f else ",r") if k == "L" else ""
    det = ("z" if c else "(x-y*z)") + ("*t" if k == "L" else "")
    nonzero = "b9*b13" if k == "L" else ("b7*b11*b8*b12" if f else "b7*b11*b9*b13")
    pivot = ",".join([f"b{j}-1"] + [f"b{i}" for i in range(0, j, 2)])
    target = outcome(k, f, c, j, m)
    script = f"""
ring rr=(0,a),({names},x,y,z{extra},g,n),dp;
minpoly=a^2+1;
matrix M[16][14]={singular(M)};
matrix B[14][1]={names};
ideal J=ideal(M*B),{pivot},g*{det}-1,n*{nonzero}-1,{conditions};
ideal G=std(J);ideal C={target};
size(reduce(C,G));dim(G);
quit;
"""
    out = subprocess.run(
        ["Singular", "-q"], input=script, capture_output=True, text=True, check=True
    )
    lines = [s for s in out.stdout.splitlines() if s and not s.startswith("//")]
    assert (
        len(lines) == 2 and lines[0] == "0" and (int(lines[1]) == -1) == (target == "1")
    ), (k, f, c, j, m, lines)
    return target != "1"


if __name__ == "__main__":
    assert __debug__
    for k, n, h in [("D", 15, 1), ("X", 15, 2), ("L", 24, 5)]:
        results = [
            check(k, f, c, j, m, conditions)
            for f, c, j in product(range(2), range(2), (0, 2, 4))
            for m, conditions in enumerate(charts(k, f, c))
        ]
        assert len(results) == n and sum(results) == h
        print(k, n, h)
    print(
        "PASS: the only possible finite group orbit comes from X with independent coefficients."
    )
