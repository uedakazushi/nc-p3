"""Pointed reconstruction and comparisons on the overlap of two charts."""
from itertools import combinations

from marked_edge_completion import I, columns, finite_support, recover, sp
from verify_edge_shift_rank import smooth, thick_plane


def transform(source, target):
    # Compare the two outer relations with each inner frame held fixed.
    def outer(tensor, transpose):
        a, b = (tensor.T, tensor) if transpose else (tensor, tensor.T)
        return columns(a.columnspace()), columns(b.nullspace()).T

    maps = []
    for right in (False, True):
        basis, _ = outer(source, right)
        _, kill = outer(target, right)
        equations = []
        for k in range(16):
            m = sp.eye(16)[k, :].reshape(4, 4)
            factors = (sp.eye(4), m) if right else (m, sp.eye(4))
            equations.append((kill*sp.kronecker_product(*factors)*basis).reshape(60, 1))
        line, = columns(equations).nullspace()
        g = line.reshape(4, 4)
        assert g.det()
        maps.append(g)
    image = sp.kronecker_product(maps[0], sp.eye(4))*source*sp.kronecker_product(sp.eye(4), maps[1]).T
    assert columns([image.reshape(256, 1), target.reshape(256, 1)]).rank() == 1
    return maps


def examples():
    e = sp.eye(16)
    yield "finite CI", sp.Matrix.vstack(
        e[0, :]-e[5, :], e[2, :]+e[8, :], e[7, :]+e[13, :],
        e[11, :]+e[14, :]-e[0, :], e[3, :]+e[12, :]-e[10, :],
        e[6, :]+e[9, :]-e[15, :])
    for name, w in [("quadric", smooth()), ("thick plane", thick_plane())]:
        yield name, columns(w.columnspace()).T
    for value in (1, 2):
        yield "skew "+str(value), sp.Matrix.vstack(*[
            e[4*i+j, :]-value*e[4*j+i, :] for i, j in combinations(I, 2)])


def check_support(rows, degree):
    from finite_rank_recognition import maximal_minors, sparse
    from flint import fmpq_poly, fmpq
    data = finite_support(rows)

    def poly(coeff):
        return fmpq_poly([fmpq(x) for x in coeff])

    h = poly(data["modulus"])
    assert h.degree() == degree and h.gcd(h.derivative()).degree() == 0
    point = list(map(poly, data["point"]))
    assert any(x.gcd(h).degree() == 0 for x in point) or (sum(point) % h == 1)
    for coeffs in maximal_minors([sparse(r) for r in rows.tolist()]):
        f = fmpq_poly([])
        for word, c in coeffs.items():
            term = fmpq_poly([c])
            for i in word:
                term = (term*point[i]) % h
            f += term
        assert f % h == 0
    assert any((x-fmpq_poly([0, 1])) % h == 0 for x in point)


def main():
    assert __debug__
    a = sp.Matrix([[1, 0, 0, 1], [2, 1, 0, 0], [0, 2, 1, 0], [0, 0, 3, 1]])
    for name, rows in examples():
        if name == "finite CI":
            check_support(rows, 20)
        else:
            assert finite_support(rows) is None
        frames = sp.kronecker_product(a, a.T)
        changed = (rows*frames.T).as_mutable()
        changed[1, :] += 3*changed[0, :]
        pair = [recover(changed, a.inv()[i, :]) for i in (0, 1)]
        assert all(w is not None for w in pair)
        forward, backward = transform(*pair), transform(*reversed(pair))
        for g, h in zip(forward, backward):
            assert g*h == (g*h)[0, 0]*sp.eye(4)
        if name == "skew 2":
            assert recover(rows, sp.Matrix([[1, 1, 0, 0]])) is None
        print("PASS", name, flush=True)
    # Length twenty concentrated at a single mark.
    e = sp.eye(16)
    rows = sp.Matrix.vstack(*[e[4*i+j, :]+e[4*j+i, :] for i, j in combinations(I, 2)])
    for i, k in [(0, 3), (1, 1), (4, 2)]:
        rows[i, :] -= e[5*k, :]
    check_support(rows, 1)
    assert recover(rows, e[0, :4]) is not None
    assert recover(sp.eye(16)[:6, :], sp.eye(4)[0, :]) is None


if __name__ == "__main__":
    main()
