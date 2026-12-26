"""Certify the smoothness of the quadric through the twenty Walsh characters."""

from itertools import combinations_with_replacement

from sympy import Matrix


def quadrics(points, modulus):
    """Homogeneous quadratic evaluation, lexicographic upper triangle."""
    return [[int(x[i]) * int(x[j]) % modulus
             for i, j in combinations_with_replacement(range(5), 2)]
            for x in points]


def kernel_residue(rows, prime, digits):
    """Reduce the unique primitive kernel line given the rank upper bound n-1.

    The integer matrix is known only modulo prime**digits. Unit operations are
    done before dividing each pivot row by its known power of the prime. The
    rows after division give constraints modulo the prime on every lift.
    """
    a = Matrix(rows) % (prime**digits)
    columns = list(range(a.cols))
    orders = []
    modulus = prime**digits
    powers = [prime**j for j in range(digits + 1)]

    def valuation(x):
        return next((j for j in range(digits) if x % powers[j+1]), digits)

    for k in range(a.cols - 1):
        e, i, j = min((valuation(a[i, j]), i, j)
                      for i in range(k, a.rows) for j in range(k, a.cols))
        if e == digits:
            raise ValueError("insufficient precision or rank")
        orders.append(e)
        a.row_swap(k, i)
        a.col_swap(k, j)
        columns[k], columns[j] = columns[j], columns[k]
        scale = powers[e]
        unit = pow(int(a[k, k] // scale), -1, modulus // scale)
        a[k, :] = (unit * a[k, :]) % modulus
        assert a[k, k] == scale
        for i in range(k + 1, a.rows):
            assert a[i, k] % scale == 0
            a[i, :] = (a[i, :] - (a[i, k] // scale) * a[k, :]) % modulus
    if any(a[i, -1] for i in range(a.cols - 1, a.rows)):
        raise ValueError("upper bound contradicted")
    sol = [0] * a.cols
    sol[columns[-1]] = 1
    for i in reversed(range(a.cols - 1)):
        r = sum(int(a[i, j]) * sol[columns[j]] for j in range(i + 1, a.cols))
        assert r % powers[orders[i]] == 0
        sol[columns[i]] = (-r // powers[orders[i]]) % prime
    return orders, sol


def hessian(coefficients):
    matrix = Matrix.zeros(5)
    for value, (i, j) in zip(coefficients, combinations_with_replacement(range(5), 2),
                             strict=True):
        matrix[i, j] += value
        matrix[j, i] += value
    return matrix


def verify():
    # Use the same labelled chart and Hensel lifts as the interpolation theorem.
    from verify_thin_center_interpolation import characters, p, digits
    rows = quadrics(characters(), p**digits)
    orders, coeffs = kernel_residue(rows, p, digits)
    assert orders == [0] * 8 + [1] * 5 + [2]
    matrix = hessian(coeffs)
    assert all(sum(int(x) * z for x, z in zip(row, coeffs)) % p == 0 for row in rows)
    residue = int(matrix.det()) % p
    assert (p, digits, residue) == (2657, 5, 221)
    print("pivot orders", orders)
    print("quadric Hessian modulo", p, matrix % p)
    print("determinant modulo", p, residue)


if __name__ == "__main__":
    verify()
