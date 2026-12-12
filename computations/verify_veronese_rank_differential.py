"""Rank and first differential for both Walsh changes of quadratic coordinates."""
from itertools import combinations_with_replacement, product

from flint import nmod_mat
from verify_three_exterior_spaces import K, S, P, X, coordinates, matrices, kernel, one
from verify_configuration_intersections import change_of_square_coordinates, squares


def check_multiples(restriction, quartics):
    # All 20 rows of quartic coefficients, including their dependencies.
    forms = restriction.transpose().tolist()
    for n, rank in [(9, 200), (10, 266)]:
        positions = {b: i for i, b in enumerate(combinations_with_replacement(K, n))}
        columns = []
        for multiplier in combinations_with_replacement(K, n-4):
            dest = [positions[tuple(sorted(f+multiplier))] for f in quartics]
            for form in forms:
                column = [0]*len(positions)
                for j, coeff in zip(dest, form):
                    column[j] = coeff
                columns.append(column)
        assert nmod_mat(columns, P).rank() == rank


def check(u, w):
    m = change_of_square_coordinates(u, w, P)
    ten = range(10)
    pairs = list(combinations_with_replacement(ten, 2))
    quartics = list(combinations_with_replacement(K, 4))
    mul = nmod_mat([[int(tuple(sorted(S[i]+S[j])) == b) for i, j in pairs]
                    for b in quartics], P)
    q = kernel(mul)
    assert q.ncols() == 20
    sym = nmod_mat([[m[a, i]*m[b, j]+int(a != b)*m[b, i]*m[a, j]
                     for i, j in pairs] for a, b in pairs], P)
    restriction = mul*sym*q
    assert restriction.rank() == 15
    check_multiples(restriction, quartics)
    shared = q*kernel(restriction)
    x = squares(u, P)
    y = x*m
    ev = nmod_mat([[a[i]*a[j]*a[k]*a[l] for i, j, k, l in quartics] for a in u], P)
    assert ev.rank() == 20 and (ev*restriction).rank() == 0
    equations = []
    incidence = []
    for p in X:
        grad = nmod_mat([[sum(shared[t, j]*((a == i)*y[p, b]+(b == i)*y[p, a])
                              for t, (a, b) in enumerate(pairs))
                          for i in ten] for j in range(5)], P)
        assert grad.rank() == 3
        # At a reduced point, alpha in the conormal is the usual
        # derivative of the restricted quartics in the four cone variables.
        all_grad = nmod_mat([[sum(q[t, j]*((a == i)*y[p, b]+(b == i)*y[p, a])
                                  for t, (a, b) in enumerate(pairs))
                              for i in ten] for j in range(20)], P)
        dsquare = nmod_mat([[(i == a)*u[p][b]+(i == b)*u[p][a]
                             for a, b in S] for i in K], P)
        alpha = dsquare*m*all_grad.transpose()
        assert alpha.rank() == 3
        rel = kernel(alpha)
        assert rel.ncols() == 17
        normal = rel.transpose()*all_grad
        assert normal.rank() == 3
        incidence.extend([[x[p, i]*row[j] for i, j in product(ten, repeat=2)]
                          for row in normal.tolist()])
        equations.extend([[x[p, i]*row[j] for i, j in product(ten, repeat=2)]
                          for row in grad.tolist()])
    jac = nmod_mat(equations, P)
    assert jac.nrows() == jac.ncols() == 100 and jac.rank() == 54
    proj = nmod_mat(incidence, P)
    assert proj.nrows() == 340 and proj.ncols() == 100 and proj.rank() == 54
    assert nmod_mat(equations+incidence, P).rank() == 54
    print("PASS F_53: conormal ranks 3, projection and stacked ranks 54")
    print("PASS F_53: restriction 15, shared 5, gradients 3 at every point, differential 54, degrees 9/10 ranks 200/266")


def main():
    u, v, w = coordinates()
    _, second = matrices()
    z = [one(nmod_mat([[sum(a[i]*second[j, 4*i+l] for i in K)
                       for l in K] for j in range(16)], P)) for a in u]
    check(u, w)
    check(v, z)


if __name__ == "__main__":
    main()
