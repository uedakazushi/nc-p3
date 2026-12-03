"""A transverse double-defect quartic on a rational (3,2) input, modulo 1009."""
from itertools import combinations_with_replacement

import numpy as np
import sympy as sp


PRIME = 1009
u, v, t = sp.symbols('u v t')


def poly(expression):
    return sp.Poly(expression, u, v, modulus=PRIME)


def table(forms, xdegree, ydegree):
    result = np.zeros(((xdegree+1)*(ydegree+1), len(forms)), dtype=np.int64)
    for column, form in enumerate(forms):
        for (i,j), coefficient in form.terms():
            assert i <= xdegree and j <= ydegree
            result[i*(ydegree+1)+j, column] = int(coefficient) % PRIME
    return result


def reduce_mod(matrix):
    work = np.asarray(matrix, dtype=np.int64).copy() % PRIME
    pivots = []
    for column in range(work.shape[1]):
        row = len(pivots)
        nonzero = np.flatnonzero(work[row:,column])
        if not len(nonzero):
            continue
        pivot = row + nonzero[0]
        work[[row,pivot]] = work[[pivot,row]]
        work[row] = work[row]*pow(int(work[row,column]),-1,PRIME) % PRIME
        multiples = work[:,column].copy()
        multiples[row] = 0
        work = (work-multiples[:,None]*work[row]) % PRIME
        pivots.append(column)
        if len(pivots) == work.shape[0]:
            break
    return work, pivots


def determinant_mod(matrix):
    work = matrix.copy()
    result = 1
    for row in range(len(work)):
        nonzero = np.flatnonzero(work[row:,row])
        if not len(nonzero):
            return 0
        pivot = row + nonzero[0]
        if pivot != row:
            work[[row,pivot]] = work[[pivot,row]]
            result = -result
        entry = int(work[row,row])
        result = result*entry % PRIME
        factors = work[row+1:,row]*pow(entry,-1,PRIME) % PRIME
        work[row+1:] = (work[row+1:]-factors[:,None]*work[row]) % PRIME
    return result


def degree_products(forms, degree):
    current = {():poly(1)}
    for size in range(1,degree+1):
        current = {key:current[key[:-1]]*forms[key[-1]]
                   for key in combinations_with_replacement(range(len(forms)),size)}
    return current


def example():
    plus, minus = v*(v-1), (v-2)*(v-4)

    def complete(value, a, b, extra):
        expression = (u+1)*a*plus + (1-u)*b*minus
        return poly(expression + (u*u-1)*(a*plus+b*minus-value+u*extra))

    return [poly(u*u*(u-1)*minus), poly(u*u*(u+1)*plus),
            complete(1,1,2,3*v*v+5*v+1), complete(v*v,3,1,7*v*v-2*v+3)]


def linking_matrix(forms):
    octic = degree_products(forms,8)
    reduced, pivots = reduce_mod(table(octic.values(),24,16))
    assert len(pivots) == 164
    free, = set(range(165)).difference(pivots)
    coefficients = np.zeros(165,dtype=np.int64)
    coefficients[free] = 1
    coefficients[pivots] = -reduced[:164,free] % PRIME

    seventh = degree_products(forms,7)
    partial = poly(0)
    for key, coefficient in zip(octic,coefficients):
        if coefficient and key.count(3):
            partial += int(coefficient)*key.count(3)*seventh[key[:-1]]
    jacobian = poly(0)
    for a,b,c in [(0,1,2),(1,2,0),(2,0,1)]:
        jacobian += forms[a]*(forms[b].diff(u)*forms[c].diff(v)-forms[c].diff(u)*forms[b].diff(v))
    beta = partial.exquo(jacobian)
    multiplier = (beta*poly(u*u-1)).exquo(poly(u*u))
    jets = [poly(1),poly(v),poly(u),poly(u*v)]
    pairs = list(combinations_with_replacement(range(4),2))
    products = [multiplier*jets[i]*jets[j] for i,j in pairs]
    sextics = list(degree_products(forms,6).values())
    reduced, pivots = reduce_mod(table(sextics+products,18,12))
    assert len(pivots) == 85 and pivots[:84] == list(range(84))
    matrix = np.zeros((4,4),dtype=np.int64)
    for k,(i,j) in enumerate(pairs):
        matrix[i,j] = matrix[j,i] = reduced[84,84+k]
    assert matrix.tolist() == [[1,669,0,168],[669,169,168,0],[0,168,0,0],[168,0,0,0]]
    return matrix


def multiplication(forms, matrix, parameter):
    top = sp.Matrix(matrix[:2,:2]); cross = sp.Matrix(matrix[:2,2:])
    tilt = -cross.inv_mod(PRIME)*top*pow(2,-1,PRIME)
    w = sp.Matrix([0,1] if parameter is None else [1,parameter])
    a = [(int(n)%PRIME) for n in tilt*w]
    b = [(int(n)%PRIME) for n in sp.Matrix([[0,-1],[1,0]])*cross.T*w]
    old = [poly(u*u),poly(u*u*v),poly(u*(b[0]+b[1]*v)),
           poly(int(w[0])+int(w[1])*v+u*(a[0]+a[1]*v))]
    return table([s*y for s in forms for y in old],5,3)


def main():
    forms = example()
    matrix = linking_matrix(forms)
    samples = [multiplication(forms,matrix,i) for i in range(9)]
    assert len(reduce_mod(multiplication(forms,matrix,None))[1]) == 16
    inverse = sp.Matrix([[i**j for j in range(9)] for i in range(9)]).inv_mod(PRIME)
    common = None
    for sample in samples:
        rows = reduce_mod(sample.T)[1]
        assert len(rows) == 16
        values = [determinant_mod(m[rows]) for m in samples]
        coefficients = inverse*sp.Matrix(values)
        minor = sp.Poly(sum(int(c)*t**i for i,c in enumerate(coefficients)),t,modulus=PRIME)
        common = minor.monic() if common is None else common.gcd(minor)
    expected = sp.Poly(t**4-239*t**3-428*t**2-234*t-114,t,modulus=PRIME)
    assert common == expected and int(common.discriminant())%PRIME == 127
    print('PASS: linking rank 4, quartic',common.as_expr(),', discriminant 127 modulo 1009')


if __name__ == '__main__':
    main()
