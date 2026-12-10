"""A finite AS point in W with zero double-alternation Gram kernel at all edges."""
import json
from itertools import combinations, combinations_with_replacement
import sympy as sp
from verify_double_middle_exceptional_membership import rational_path, anchor_checks, cut
from verify_finite_torus_all_tangents import rank_chart


def gram_certificates(tensor):
    certificates = []
    for shift in range(4):
        matrix = cut(tensor,shift)
        columns = list(matrix.rref()[1])
        assert len(columns) == 6
        forms = [matrix[:,j].reshape(4,4) for j in columns]
        rows = []
        for a,b in combinations(range(4),2):
            for c,d in combinations(range(4),2):
                row = []
                for i,j in combinations_with_replacement(range(6),2):
                    value = forms[i][a,c]*forms[j][b,d]-forms[i][a,d]*forms[j][b,c]
                    if i != j:
                        value += forms[j][a,c]*forms[i][b,d]-forms[j][a,d]*forms[i][b,c]
                    row.append(value)
                rows.append(row)
        alternation = sp.Matrix(rows)
        assert alternation.shape == (36,21)
        selected_rows,selected_cols = rank_chart(alternation)
        assert selected_cols == list(range(21))
        determinant = alternation.extract(selected_rows,selected_cols).det(method='domain-ge')
        assert determinant != 0
        certificates.append({'edge':shift,'relation_basis_columns':columns,
                             'minor_rows':selected_rows,'nonzero_minor':str(determinant),
                             'gram_kernel_dimension':0})
    return certificates


if __name__ == '__main__':
    anchor,_ = rational_path(specialize=True)
    print(json.dumps({'field':'Q','anchor':anchor_checks(anchor),
                      'all_four_edges':gram_certificates(anchor),
                      'scope':'All four double-alternation Gram kernels vanish at the existing finite AS anchor. '
                              'AS and component membership use the proved all-order deformation and rank10 theorem.',
                      'result':'PASS'},indent=2))
