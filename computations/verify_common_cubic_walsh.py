"""Exact cubic restriction and double-point defects for both split Walsh pairs."""
from itertools import combinations_with_replacement as monomials, product

from flint import nmod_mat
from verify_three_exterior_spaces import K, P, S, coordinates, kernel, matrices, one
from verify_configuration_intersections import change_of_square_coordinates, squares
from verify_double_sextic_walsh import derivative

CUBICS = list(monomials(range(10), 3))


def restriction(change):
    terms = list(monomials(K, 6))
    index = {q: i for i, q in enumerate(terms)}
    columns = []
    entries = [[(i, int(change[i, j])) for i in range(10) if change[i, j]]
               for j in range(10)]
    for q in CUBICS:
        coeff = [0] * len(terms)
        for (a, i), (b, j), (c, k) in product(*(entries[t] for t in q)):
            coeff[index[tuple(sorted(S[a] + S[b] + S[c]))]] += i*j*k
        columns.append([v % P for v in coeff])
    return nmod_mat(columns, P).transpose()


def cone_test(points):
    quartics = list(monomials(K, 4))
    values = nmod_mat([[derivative(list(map(int, p)), q) for q in quartics]
                       for p in points], P)
    assert values.rank() == 20
    direction = (1, 2, 3, 4)
    diff = nmod_mat([[sum(q.count(i)*direction[i] for i in K
                          if tuple(sorted(m + (i,))) == q)
                      for q in quartics] for m in monomials(K, 3)], P)
    assert (diff*kernel(values)).rank() == 15
    print('F_53: directional derivative rank 15')


def check(first, other):
    x = [list(map(int, row)) for row in squares(first, P).tolist()]
    base = restriction(nmod_mat([[int(i == j) for j in range(10)] for i in range(10)], P))
    opposite = restriction(change_of_square_coordinates(first, other, P).inv())
    both = nmod_mat(base.tolist() + opposite.tolist(), P)
    assert base.rank() == opposite.rank() == 84 and both.rank() == 148
    jets = nmod_mat([[derivative(p, mon, i) for mon in CUBICS]
                     for p in x for i in range(10)], P)
    assert jets.rank() == 188
    common = kernel(both)
    assert common.ncols() == 72 and (jets*common).rank() == 60
    grads = [list(map(int, row)) for row in (jets*common).tolist()]
    jacobian = nmod_mat([[p[j] * grads[10*t+i][a] % P
                          for t, p in enumerate(x) for a in range(72)]
                         for i, j in product(range(10), repeat=2)], P)
    assert jacobian.rank() == 54
    left = kernel(jets.transpose()).tolist()
    forms = kernel(jets)
    rows = []
    for t, p in enumerate(x):
        block = nmod_mat(left[10*t:10*t+10], P).transpose()
        for j in range(10):
            hessian = nmod_mat([[derivative(p, mon, i, j) for mon in CUBICS]
                                for i in range(10)], P)
            rows.append((block*hessian*forms).entries())
    assert nmod_mat(rows, P).rank() == 66
    print('F_53: restriction 148, jets 188, common gradient 60, transform 54, jet differential',
          nmod_mat(rows, P).rank())


if __name__ == '__main__':
    assert __debug__ and P == 53
    u, v, w = coordinates()
    _, second = matrices()
    z = [one(nmod_mat([[sum(a[i]*second[j, 4*i+l] for i in K) for l in K]
                       for j in range(16)], P)) for a in u]
    for points in (u, v, w, z):
        cone_test(points)
    check(u, w)
    check(v, z)
