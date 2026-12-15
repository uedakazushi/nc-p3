"""Cross-check the degree-six certificate against an independent top cut."""
from itertools import combinations, product
from math import comb
from finite_rank_recognition import I, ONE, Paths, fmpq_mat, sparse, sp
from finite_middle_pairing import accepts, fits, middle_data, lift_pairing, recover, small_cut
from verify_finite_rank_recognition import walsh_sample


def top_pairing(full, p):
    m = fmpq_mat(44, 44)
    for i, word in enumerate(full.bases[(p+2) % 4][6]):
        for j in range(44):
            m[i, j] = full.image(p, word, 6, j).get(0, 0)
    return m


def compare(edges, quartics, solve):
    full = Paths(edges, quartics)
    for n in range(1, 13):
        assert full.check(n, sum(sum(w) == n for w in product(I, repeat=4)))
    assert full.top_socle(12) and full.check(13, 0)
    certificates = [top_pairing(full, p) for p in I]
    assert accepts(edges, quartics, certificates)
    short = small_cut(edges, quartics)
    assert all(len(row) == 7 for row in short.bases)
    data = middle_data(short, 0)
    valid = certificates[0]
    if solve:
        for p, witness in enumerate(certificates):
            computed, size, bits = lift_pairing(middle_data(short, p))
            i, j = next((i, j) for i in range(44) for j in range(44) if witness[i, j])
            assert witness*computed[i, j] == computed*witness[i, j]
            print(p, "last system width", size, "CRT bits", bits, flush=True)
    else:
        # Sparse coordinate seeds make the noncentral quantum example small over QQ.
        seeds = [fmpq_mat([[int(i == j)] for i in range(44)]) for j in range(44)]
        computed = recover(data, seeds=seeds)
        i, j = next((i, j) for i in range(44) for j in range(44) if valid[i, j])
        assert computed is not None and valid*computed[i, j] == computed*valid[i, j]
    wrong = fmpq_mat(valid)
    for i in range(44):
        wrong[i, 0] += wrong[i, 1]
    assert wrong.det() and not fits(data, wrong)
    assert not fits(data, fmpq_mat(44, 44))
    print("PASS: four invertible pairings, all seven ranks, two negative controls", flush=True)


def normal():
    edges = [[{4*j+i: ONE, 4*i+j: -2*ONE} for i, j in combinations(I, 2)] for p in I]
    powers = [[{(i,)*4: ONE} for i in I] for p in I]
    compare(edges, powers, False)
    assert not accepts(edges, [q[:-1]+[q[0]] for q in powers])


def walsh():
    w = walsh_sample()
    edges = []
    for _ in I:
        edges.append([sparse(c) for c in w.columnspace()])
        w = sp.Matrix(16, 16, [w[64*(i % 4)+i//4] for i in range(256)])
    paths = Paths(edges)
    assert all(paths.check(n, comb(n+3, 3)) for n in range(1, 6))
    centers = paths.center()
    compare(edges, [[z[p] for z in centers[1:]] for p in I], True)


if __name__ == "__main__":
    normal()
    walsh()
