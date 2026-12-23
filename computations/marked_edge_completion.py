"""Recover the AS window with a specified rational fixed point on edge 12.

A negative answer concerns this mark only. Run over QQ, testing the geometric
conditions over the algebraic closure. Input: {"rows": six rows of length 16,
"point": four coordinates on the first side}. Output tensor in order 0123.
"""
import argparse
import json
from pathlib import Path

from finite_rank_recognition import I, recognize, sp


def columns(vectors):
    return sp.Matrix.hstack(*vectors)


def finite_support(rows):
    """Square-free univariate representation of the first projection, or None.

    The two preliminary rank tests apply to arbitrary six-planes. No window,
    algebraic root or rational point is required.
    """
    from finite_rank_recognition import (finite_edge_by_minors, fmpq_mat, maximal_minors,
                                         monomials, reduction, sparse)
    if rows.shape != (6, 16) or rows.rank() != 6 or any(x.is_Rational is not True for x in rows):
        raise ValueError("expected a rational six-plane")
    rel = [sparse(row) for row in rows.tolist()]
    if not finite_edge_by_minors(rel):
        return None
    minors = maximal_minors(rel)
    words = monomials(4)
    indices = {w: i for i, w in enumerate(words)}
    free, _ = reduction(({indices[k]: c for k, c in m.items()} for m in minors), 35)
    target = {w: i for i, w in enumerate(monomials(5))}

    def times(j, w):
        return target[tuple(sorted((j,)+w))]

    relations = ({times(j, k): c for k, c in m.items()} for m in minors for j in I)
    basis, images = reduction(relations, 56)
    if len(free) != 20 or len(basis) != 20:
        raise ArithmeticError("finite section ranks")
    maps = [fmpq_mat([[images[times(j, words[k])].get(i, 0) for k in free]
                     for i in range(20)]) for j in I]

    def combination(t, matrices):
        return sum((m*(t**i) for i, m in enumerate(matrices)), fmpq_mat(20, 20))

    unit = next(m for t in range(61) if (m := combination(t, maps)).rank() == 20)
    inv = unit.inv()
    coords = [inv*m for m in maps]

    def trace(m):
        return sum(m[i, i] for i in range(20))

    for t in range(571):
        g = combination(t, coords)
        poly = g.charpoly()
        h = poly//poly.gcd(poly.derivative())
        d = h.degree()
        powers = [inv*unit]
        for _ in range(2*d-1):
            powers.append(powers[-1]*g)
        tr = [trace(m) for m in powers]
        gram = fmpq_mat([[tr[i+j] for j in range(d)] for i in range(d)])
        rhs = fmpq_mat([[trace(m*x) for x in coords] for m in powers[:d]])
        coeff = gram.inv()*rhs
        for i, x in enumerate(coords):
            error = x-sum((powers[j]*coeff[j, i] for j in range(d)), fmpq_mat(20, 20))
            if error.charpoly() != fmpq_mat(20, 20).charpoly():
                break
        else:
            return {"modulus": [str(h[j]) for j in range(d+1)],
                    "point": [[str(coeff[j, i]) for j in range(d)] for i in I]}
    raise ArithmeticError("separating element bound exceeded")


def marked(rows, p, *, second_point=None):
    """Use P on the first side, optionally the second side of a different Q.

    For AS recovery the pair must satisfy P = shift^4(Q).
    Omission retains the original diagonal (fixed-mark) test.
    """
    if (rows.shape != (6, 16) or p.shape != (1, 4)
            or any(x.is_Rational is not True for x in (*rows, *p))
            or rows.rank() != 6 or p.is_zero_matrix):
        raise ValueError("expected six independent rational rows and a projective point")
    # Keep the two kernels distinct, even at multiple points.
    r = rows.T
    first = sp.kronecker_product(p, sp.eye(4))*r
    line = first.T.nullspace()
    if len(line) != 1:
        return None
    c = line[0].T if second_point is None else second_point
    if c.shape != (1, 4) or c.is_zero_matrix or any(x.is_Rational is not True for x in c):
        raise ValueError("expected four rational coordinates for the second point")
    second = sp.kronecker_product(sp.eye(4), c)*r
    if second.rank() != 3:
        return None
    d1 = r*columns(first.nullspace())
    d2 = r*columns(second.nullspace())
    u = sp.Matrix(4, 12, lambda i, j: d1[4*i+j//3, j % 3])
    v = sp.Matrix(12, 4, lambda i, j: d2[4*(i % 4)+j, i//4])
    left, right = v.T.nullspace(), u.nullspace()
    if len(left) != 9 or len(right) != 9:
        return None
    # Before quotienting: the six changes of lifts are always in the kernel.
    relations = sp.kronecker_product(sp.eye(3), r, sp.eye(3))
    phi = sp.kronecker_product(columns(left).T, columns(right).T)*relations
    ker = phi.to_DM().to_field().nullspace()
    if ker.shape[0] != 7:
        return None
    lifts = sp.Matrix.hstack(sp.kronecker_product(sp.eye(3), u.reshape(48, 1)),
                             sp.kronecker_product(v.reshape(48, 1), sp.eye(3)))
    images = relations*ker.to_Matrix().T
    pivots = lifts.row_join(images).to_DM().rref()[1]
    if len(pivots) != 7 or pivots[:6] != tuple(range(6)):
        raise ArithmeticError("inconsistent lift subspace")
    w = sp.zeros(16)
    # First the four columns with last index zero, then the twelve
    # remaining columns ordered by (2,3) with last index positive.
    w[:4, 4:], w[4:, :4] = u, v
    w[4:, 4:] = images[:, pivots[6]-6].reshape(12, 12)
    return w[:, [i if j == 0 else 4+3*i+j-1 for i in I for j in I]]


def recover(rows, p, *, second_point=None):
    w = marked(rows, p, second_point=second_point)
    if w is None or recognize(w, as_only=True) is not True:
        return None
    middle = sp.Matrix(16, 16, lambda i, j: w[4*(j % 4)+i//4, 4*(i % 4)+j//4])
    if sp.Matrix.vstack(rows, middle.T).rank() != 6:
        raise ArithmeticError("incorrect middle edge")
    return w


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--finite-support", action="store_true",
                        help="ignore point and return an ascending-power representation or null for nonfinite")
    args = parser.parse_args()
    obj = json.loads(args.file.read_text())

    def numbers(row):
        if not isinstance(row, list) or any(type(x) not in (int, str) for x in row):
            parser.error("use integer or rational string entries")
        return [sp.Rational(x) for x in row]

    data = sp.Matrix([numbers(row) for row in obj["rows"]])
    if args.finite_support:
        print(json.dumps(finite_support(data)))
        raise SystemExit
    window = recover(data, sp.Matrix([numbers(obj["point"])]))
    print(json.dumps({"marked_tensor": None if window is None else list(map(str, window))}))
