"""Exact middle-degree gluing certificates over QQ for equal normal cuts.

The caller supplies a standard finite Frobenius candidate and a normal cut.
Use four path positions also for the two-period example, repeating both rows.
The prescribed profile is a cheap preliminary rejection test.
"""
import argparse
from math import comb, isqrt

from flint import nmod_mat, nmod, fmpq

from finite_rank_recognition import I, ONE, Paths, add, fmpq_mat, product, reduction, sparse, sp
from verify_twenty_point_companion import gram_half, flip, tensor, J


def third_space(edges, p):
    """W_3 in R_p tensor V, using the 24 coordinates of the first inclusion."""
    def columns(start):
        return sp.Matrix(16, 6, lambda i, j: edges[start % 4][j].get(i, 0))
    a = sp.kronecker_product(columns(p), sp.eye(4))
    b = sp.kronecker_product(sp.eye(4), columns(p+1))
    basis = a.row_join(-b).nullspace()
    assert len(basis) == 4
    return [sparse(v[:24, :]) for v in basis]


def low_third(edges, left, m):
    # An injective d_4 follows from absence of low left socle.
    for p in I:
        w = third_space(edges, p)
        ranks = []
        for j in range(m):
            end = (p+3+j) % 4
            dims = [len(v) for v in left.bases[-end % 4]]
            steps = left.steps[-end % 4][j+1]
            mat = fmpq_mat(6*dims[j+1], 4*dims[j])
            for h, column in enumerate(w):
                for key, c in column.items():
                    a, letter = divmod(key, 4)
                    for x in range(dims[j]):
                        for y, val in steps[4*x+letter].items():
                            mat[a*dims[j+1]+y, h*dims[j]+x] += c*val
            rank = mat.rank()
            if rank != 4*dims[j]-(dims[j-1] if j else 0):
                return False
            ranks.append(rank)
        if not p:
            print("Third differential:", ranks, flush=True)
    return True


def glue(right, left, p, m, solve):
    """F(xa,y) = G(x,ay). Eliminate G using the chosen left word basis."""
    end = -(p+2*m) % 4
    a = len(right.bases[p][m])
    b = len(right.bases[p][m+1])
    if a != len(left.bases[end][m]) or b != len(left.bases[end][m-1]):
        return False
    r, l = right.steps[p][m+1], left.steps[end][m]
    positions = {word: h for h, word in enumerate(left.bases[end][m-1])}
    pivots = [4*positions[word[:-1]]+word[-1] for word in left.bases[end][m]]
    if any(l[q] != {i: ONE} for i, q in enumerate(pivots)):
        raise ValueError("not a quotient word basis")

    def entry(i, q):
        y, letter = divmod(q, 4)
        return {b*z+y: c for z, c in r[4*i+letter].items()}

    def equations():
        rest = sorted(set(l)-set(pivots))
        for i in range(a):
            row = [entry(i, q) for q in pivots]
            for q in rest:
                relation = entry(i, q)
                for z, c in l[q].items():
                    add(relation, row[z], -c)
                yield relation

    free, proj = solve(equations(), b*b)
    if len(free) != 1:
        return False
    f = [proj[i].get(0, 0) for i in range(b*b)]
    if fmpq_mat(b, b, f).rank() != b:
        return False
    g = fmpq_mat(a, a, [sum(c*f[z] for z, c in entry(i, q).items())
                        for i in range(a) for q in pivots])
    return g.rank() == a


def central(right, left, p, m, solve):
    """Test the middle relation. No basis or multiplication above m is used."""
    end = -(p+2*m) % 4
    a = len(right.bases[p][m])
    b = len(right.bases[p][m-1])
    c = len(left.bases[end][m-1])
    if a != len(left.bases[end][m]):
        return False
    r, l = right.steps[p][m], left.steps[end][m]

    # The image of R with left coefficients of degree m-1.
    rows = []
    for i in range(b):
        for relation in right.edges[(p+m-1) % 4][:6]:
            row = {}
            for key, coeff in relation.items():
                x, y = divmod(key, 4)
                for h, value in r[4*i+x].items():
                    index = 4*h+y
                    row[index] = row.get(index, 0)+coeff*value
            rows.append({k: v for k, v in row.items() if v})
    if len(reduction(iter(rows), 4*a)[0]) != c:
        return False

    def equations():
        for row in rows:
            for j in range(c):
                result = {}
                for key, coeff in row.items():
                    h, y = divmod(key, 4)
                    for k, value in l[4*j+y].items():
                        index = a*h+k
                        result[index] = result.get(index, 0)+coeff*value
                yield {k: v for k, v in result.items() if v}

    free, proj = solve(equations(), a*a)
    if len(free) != 1:
        return False
    g = fmpq_mat(a, a, [proj[i].get(0, 0) for i in range(a*a)])
    return g.rank() == a


def rational_lift(x, m):
    """Try a small fraction. Only substitution in QQ will certify it."""
    bound = isqrt(m//2)
    a, b = m, x
    u, v = 0, 1
    while b > bound:
        a, b, u, v = b, a % b, v, u-(a//b)*v
    if abs(v) > bound:
        return None
    return fmpq(b, v)


def certified_kernel(rows, size):
    """For the fixed Walsh control. Failure to reconstruct is inconclusive."""
    rows = list(rows)
    modulus, crt, free = 1, [0]*size, None
    prime = 1 << 30
    for trial in range(20):
        prime = int(sp.prevprime(prime))
        mat = nmod_mat(len(rows), size, prime)
        for i, row in enumerate(rows):
            for j, x in row.items():
                mat[i, j] = nmod(x, prime)
        _, rank = mat.rref(inplace=True)
        if rank != size-1:
            raise ValueError("unexpected modular rank")
        q = next((i for i in range(rank) if not mat[i, i]), rank)
        if free is None:
            free = q
        if q != free:
            continue
        inv = pow(modulus, -1, prime)
        for j in range(size):
            x = 1 if j == q else -int(mat[j-(j > q), q])
            crt[j] += modulus*((x-crt[j])*inv % prime)
        modulus *= prime
        f = [rational_lift(x, modulus) for x in crt]
        if None not in f and f[q] == ONE and all(
                not sum(x*f[j] for j, x in row.items()) for row in rows):
            print("Rational kernel:", len(rows), size, rank, q, trial+1, flush=True)
            return [q], {j: {0: x} for j, x in enumerate(f)}
    raise ValueError("rational reconstruction inconclusive")


def walsh_control(single):
    from verify_finite_rank_recognition import walsh_sample
    w = walsh_sample()
    edges = []
    for p in I:
        edges.append([sparse(c) for c in w.columnspace()])
        entries = list(w)
        w = sp.Matrix(16, 16, [entries[64*(i % 4)+i//4] for i in range(256)])
    paths = Paths(edges)
    assert all(paths.check(n, comb(n+3, 3)) for n in range(1, 6))
    centers = paths.center()
    cut = [[centers[j+1][p] for j in I] for p in I]
    assert middle(edges, 4, quartics=cut, single=single, solve=certified_kernel)
    print("Walsh, direction (0,0,0,0), length", 6 if single else 7, flush=True)


def middle(edges, d, squares=None, quartics=None, *, single=False, solve=reduction):
    m = 2*d-2
    assert (d == 2 and squares is not None and quartics is None) or (
        d == 4 and squares is None and quartics is not None)
    relations = edges if squares is None else [r+squares for r in edges]
    opposite = [[{4*(k % 4)+k//4: v for k, v in row.items()}
                 for row in relations[(-p-2) % 4]] for p in I]
    back = None if quartics is None else [
        [{word[::-1]: v for word, v in row.items()} for row in quartics[-p % 4]]
        for p in I]
    right, left = Paths(relations, quartics), Paths(opposite, back)
    for j in range(1, m+1 if single else m+2):
        size = sum(sum(v) == j for v in product(range(d), repeat=4))
        if not right.check(j, size) or (j <= m and not left.check(j, size)):
            return False
    check = central if single else glue
    return (right.top_socle(m) and left.top_socle(m) and low_third(edges, left, m)
            and all(check(right, left, p, m, solve) for p in I))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--walsh", choices=["6", "7", "both"])
    args = parser.parse_args()
    b = gram_half(1)
    raw = [b, b[:, flip]*tensor(sp.eye(4), J)]
    edges = [[sparse(r.row(i)) for i in range(6)] for r in raw]*2
    assert middle(edges, 2, squares=[{5*i: ONE} for i in I])
    assert middle(edges, 2, squares=[{5*i: ONE} for i in I], single=True)
    print("Two-period square cut, through lengths two and three.", flush=True)
    edges = [[{4*j+i: ONE, 4*i+j: -2*ONE} for i in I for j in range(i+1, 4)] for p in I]
    quartics = [[{(i,)*4: ONE} for i in I] for p in I]
    assert middle(edges, 4, quartics=quartics)
    assert not middle(edges, 4, quartics=[q[:-1]+[q[0]] for q in quartics])
    assert middle(edges, 4, quartics=quartics, single=True)
    assert not middle(edges, 4, quartics=[q[:-1]+[q[0]] for q in quartics], single=True)
    print("Noncentral quantum fourth powers through lengths six and seven and infinite control.")
    if args.walsh in ("7", "both"):
        walsh_control(False)
    if args.walsh in ("6", "both"):
        walsh_control(True)


if __name__ == '__main__':
    main()
