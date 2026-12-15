"""Recover all four relations, including nilpotent information, over QQ."""
from itertools import permutations, product

import sympy as sp
from flint import fmpq_mat

from finite_cofactor_pencil import I, action, analyze, chart
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_rank_recognition import binary_sample, change, walsh_sample
from verify_simple_weight_torus import B, C, monomial_chart, solve_chart


def check(name,w,expected=None):
    data = analyze(w)
    assert data['four_finite']
    if expected is not None:
        assert data['support']==expected
    table, f, inv = chart(list(w))
    first, third = action(table, f, inv)
    for i,j in product(I,repeat=2):
        assert table[i,j]*inv == first[i]*third[j] == third[j]*first[i]
    for entries in data['edge_maps']:
        E = fmpq_mat(entries)
        M = fmpq_mat(16,16,[str(c) for c in w])
        assert E.rank()==10 and M.rank()==6 and E*M==fmpq_mat(20,16)
        w = sp.Matrix(16,16,[w[64*(i%4)+i//4] for i in range(256)])
    print('PASS:',name,'four kernels, support',data['support'],flush=True)


def test():
    poly = sp.zeros(16)
    for i,j,k,l in permutations(I):
        poly[4*i+j,4*k+l] = sp.LeviCivita(i,j,k,l)
    assert analyze(poly)==dict(four_finite=False)
    assert analyze(sp.zeros(16))==dict(four_finite=False)
    print('PASS: positive-dimensional and zero inputs',flush=True)
    check('Walsh',change(walsh_sample()),20)
    check('binary',change(binary_sample(False)),20)
    double = double_middle_display("diagonal",sp.Integer(2),sp.Rational(1,2),sp.eye(2))
    first, second = solve_chart(monomial_chart()[0])
    for i,data in enumerate([double,first,second]):
        w = sp.Matrix(16,16,[sp.sympify(data.get(word,0)).subs({B:3,C:5})
                             for word in product(I,repeat=4)])
        check('torus '+str(i),change(w),4 if i==0 else 2)


if __name__ == '__main__':
    test()
