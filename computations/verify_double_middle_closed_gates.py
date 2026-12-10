"""The unique negative-root 0112 display and the uniform zero-central contraction."""
from itertools import product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_middle_torus import forms, recurrence
from verify_simple_weight_torus import rotate
from verify_finite_torus_slices import conormal


def double_middle_display(kind, alpha, beta, first):
    A, B = forms(kind, alpha, beta)
    mixed = recurrence(A, B, first)
    assert mixed[-1] == first
    tensor = {(0,3,0,3):sp.Integer(1), (3,0,3,0):sp.Integer(1)}
    if kind == 'diagonal':
        tensor.update({(1,1,1,1):sp.Integer(1), (2,2,2,2):sp.Integer(1)})
    else:
        for i in range(4):
            tensor[tuple(2 if j == i else 1 for j in range(4))] = sp.Integer(1)
    for i in range(4):
        for j,k in product((1,2), repeat=2):
            for word,mat in (((0,3,j,k),A[i]), ((3,0,j,k),B[i]),
                             ((0,j,3,k),mixed[i])):
                tensor[rotate(word,(-i) % 4)] = mat[j-1,k-1]
    return tensor


def verify():
    words = tuple(product(range(4), repeat=4))
    pairs = tuple(product(range(4), repeat=2))
    tensor = double_middle_display('tangent',sp.Integer(1),sp.Integer(-1),
                                   sp.Matrix([[0,1],[1,0]]))
    cuts = []
    for i in range(4):
        matrix = sp.Matrix([[tensor.get(rotate(p+q,(-i) % 4),0)
                             for q in pairs] for p in pairs])
        cuts.append(matrix.rank())
        one = sp.Matrix([[tensor.get(rotate((j,)+q,(-i) % 4),0)
                          for q in product(range(4),repeat=3)] for j in range(4)])
        assert one.rank() == 4
    assert cuts == [6]*4
    equations = conormal(tensor,(0,1,2,3)) + conormal(tensor,(1,2,3,0))
    assert len(equations) == 200
    weights = (0,1,1,2)
    kernels, columns = [], 0
    for degree in range(9):
        block_words = [q for q in words if sum(weights[j] for j in q) == degree]
        rows = [r for r in equations if any(q in r for q in block_words)]
        assert all(sum(weights[j] for j in q) == degree
                   for r in rows for q,value in r.items() if value)
        matrix = sp.Matrix([[r.get(q,0) for q in block_words] for r in rows])
        kernels.append(len(block_words)-DomainMatrix.from_Matrix(matrix).to_field().rank())
        columns += len(block_words)
    assert columns == 256 and kernels == [0,2,7,18,21,18,7,2,0]
    zero_central_support = {(0,3,0,3),(3,0,3,0)} | {
        q for q in words if q.count(0) == q.count(3) == 1}
    eta = (1,-1,-1,1)
    assert {sum(eta[j] for j in q) for q in zero_central_support} == {0,4}
    assert {q for q in zero_central_support if sum(eta[j] for j in q) == 4} == {
        (0,3,0,3),(3,0,3,0)}
    return {'coefficient_field':'Q; algebraic closure of characteristic zero',
            'unique_negative_root_display':True,'all_cut_ranks':cuts,
            'all_one_letter_ranks':[4]*4,'schur_rows':200,'variables':256,
            'weight_kernel_dimensions':kernels,'tangent_dimension':sum(kernels),
            'zero_central_contraction_weights':eta,'result':'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
