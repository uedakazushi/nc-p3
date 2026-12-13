"""Dimension bounds for the leading Gram equations at a curvilinear fixed mark.

Run python3 computations/verify_positive_curve_mark.py with Singular on PATH.
All ideals are homogeneous over Z.  The proof uses upper bounds modulo 32003.
"""
import itertools
import os
import subprocess

SQUARES = ((1, 1), (2, 2))
MIXED = ((1, 1), (1, 2))
VARIABLES = [f"{v}{i}" for v in "abpqrs" for i in range(3)]
WEDGES = [f"{p}0*{q}{i}-{p}{i}*{q}0" for p, q in ("pq", "rs") for i in (1, 2)]


def mon(i, j, k, l):
    return (*sorted((i, k)), *sorted((j, l)))


def coefficients(generators, hx, hy):
    excluded = {mon(i, j, k, l) for i, j in generators
                for k, l in itertools.product(range(3), repeat=2)}
    terms = {}
    for i, j in itertools.product(range(3), repeat=2):
        for var, (k, l) in zip("pq", hy):
            terms.setdefault(mon(i, k, j, l), []).append(f"a{i}*{var}{j}")
        for var, (k, l) in zip("rs", hx):
            terms.setdefault(mon(k, i, l, j), []).append(f"b{i}*{var}{j}")
    return ["+".join(v) for key, v in terms.items() if key not in excluded]


def dimension(equations):
    code = ("ring R=32003,(" + ",".join(VARIABLES) + "),dp;ideal I="
            + ",".join(equations) + ';ideal J=std(I);print("DIM="+string(dim(J)));quit;')
    result = subprocess.run([os.environ.get("SINGULAR_BIN", "Singular"), "-q"],
                            input=code, capture_output=True, text=True, check=True)
    lines = result.stdout.splitlines()
    if "?" in result.stdout or not lines or not lines[-1].startswith("DIM="):
        raise RuntimeError((result.stdout, result.stderr))
    return int(lines[-1][4:])


def main():
    cases = [
        ("uv,XY", [(0, 0), (1, 1)], [SQUARES], [SQUARES], 8, 9),
        ("uY,Xv", [(0, 1), (1, 0)], [SQUARES], [SQUARES], 8, 9),
        ("uW,XY", [(0, 2), (1, 1)], [SQUARES], [SQUARES, MIXED], 9, 10),
        ("XY,ZW", [(1, 1), (2, 2)], [SQUARES, MIXED], [SQUARES, MIXED], 12, 12),
    ]
    for name, gens, xs, ys, full, partial in cases:
        values = []
        for hx, hy in itertools.product(xs, ys):
            eqs = coefficients(gens, hx, hy)
            values.append([dimension(eqs + WEDGES)] + [
                dimension(eqs + WEDGES[:i] + WEDGES[i+1:]) for i in range(4)])
        maxima = [max(col) for col in zip(*values)]
        print(name, maxima)
        if maxima[0] > full or max(maxima[1:]) > partial:
            raise ArithmeticError(name)
    for gen in ((0, 0), (0, 1), (1, 1)):
        eqs = coefficients([gen], SQUARES, SQUARES)
        dim = dimension(eqs)
        print("single", gen, dim)
        if dim > 12:
            raise ArithmeticError(gen)
        if gen == (0, 0):
            one = [dimension(eqs + [w]) for w in WEDGES]
            print("one wedge", one)
            if max(one) > 11:
                raise ArithmeticError(one)
    print("PASS: 47 homogeneous ideals over F_32003")


if __name__ == "__main__":
    main()
