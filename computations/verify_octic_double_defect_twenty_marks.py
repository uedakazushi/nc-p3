"""The fixed off-line Fitting locus obstructs twenty marks on this rational input."""
from itertools import combinations, combinations_with_replacement

import sympy as sp
from sympy.polys.matrices import DomainMatrix

import verify_octic_double_defect_quartic as example

PRIME = 1009


def domain_matrix(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.GF(PRIME))


def main():
    # Double the last generator to keep all interpolation matrices integral.
    old = [example.u**2, example.u**2*example.v, example.u*(example.v+1),
           2*example.v-2-9*example.u]
    pairs = list(combinations_with_replacement(range(4),2))
    products = [example.inputs[i]*example.inputs[j] for i,j in pairs]
    coefficients = example.coefficients([q*y for y in old for q in products],8,5)
    system = example.symmetric_relations(0,coefficients)
    kernel = domain_matrix(system).nullspace().to_Matrix()
    assert kernel.shape == (1,100)
    entries = kernel.reshape(10,10)
    assert domain_matrix(entries).rank() == 10
    coordinates = sp.symbols('X:4')
    monomials = [coordinates[i]*coordinates[j] for i,j in pairs]
    values = entries*sp.Matrix(monomials)
    quadratic = {(i,j):sp.Poly(q,*coordinates,modulus=PRIME)
                 for (i,j),q in zip(pairs,values)}
    quadratic.update({(j,i):q for (i,j),q in list(quadratic.items())})
    degrees = [(i,j,k,4-i-j-k) for i in range(5) for j in range(5-i)
               for k in range(5-i-j)]
    rows = []
    for i,j in combinations(range(4),2):
        for k,l in combinations(range(4),2):
            minor = quadratic[i,k]*quadratic[j,l]-quadratic[i,l]*quadratic[j,k]
            rows.append([minor.coeff_monomial(exponent) for exponent in degrees])
    assert domain_matrix(sp.Matrix(rows)).rank() == 20
    print('PASS: rank-one minors span 20 quartics modulo 1009; fixed off-line marks require at most 19.')


if __name__ == '__main__':
    main()
