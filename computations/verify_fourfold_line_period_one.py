"""Universal characteristic-zero one-shift witness for the symmetric lift layer.

All computations are polynomial identities over QQ in seven parameters plus
an independent parity parameter e. The e -> -e relation-space comparison
proves the one-shift for both parities, including every parameter degeneration.
AS recognition and the external normal-form theorem are separate inputs.
"""
import json
import sympy as sp


def relations(bw, dw, bz, dz, a, b, c, e):
    def row(terms):
        v = sp.zeros(1, 16)
        for (i, j), value in terms.items():
            v[0, 4*i+j] += value
        return v
    kappa = (bz*dw-dz*bw)/2
    return sp.Matrix.vstack(
        row({(0, 1): 1, (1, 0): 1}),
        row({(0, 2): 1, (2, 0): -1, (0, 1): -bw}),
        row({(1, 2): 1, (2, 1): -1, (0, 1): -dw}),
        row({(0, 3): 1, (3, 0): -1, (0, 1): -bz}),
        row({(1, 3): 1, (3, 1): -1, (0, 1): -dz}),
        row({(3, 2): 1, (2, 3): -1, (0, 0): -a,
             (1, 1): -b, (0, 1): -kappa-e*c}))


def main():
    bw, dw, bz, dz, a, b, c, e = sp.symbols('bw dw bz dz a b c e')
    r = relations(bw, dw, bz, dz, a, b, c, e)
    target = relations(bw, dw, bz, dz, a, b, c, -e)
    g = sp.diag(-1, 1, 1, 1)
    g[0, 2], g[0, 3] = dw, dz
    assert g*g == sp.eye(4)
    transformed = r*sp.kronecker_product(g, g).T
    pivots = [4, 8, 9, 12, 13, 14]
    transition = transformed[:, pivots]*target[:, pivots].inv()
    assert all(sp.expand(x) == 0 for x in transformed-transition*target)
    determinant = sp.factor(transition.det())
    assert determinant in (1, -1)
    # The same fixed triangular basis removes both inner derivations.
    # Old s = new s - h_s, h_s=(d_s/2)u-(b_s/2)v.
    change = sp.eye(4)
    change[0, 2], change[1, 2] = -dw/2, bw/2
    change[0, 3], change[1, 3] = -dz/2, bz/2
    normalized = r*sp.kronecker_product(change, change).T
    pure = relations(0, 0, 0, 0, a, b, c, e)
    transition2 = normalized[:, pivots]*pure[:, pivots].inv()
    assert all(sp.expand(x) == 0 for x in normalized-transition2*pure)
    assert sp.factor(transition2.det()) in (1, -1)
    assert change*g*change.inv() == sp.diag(-1, 1, 1, 1)
    print(json.dumps({'field': 'QQ(bw,dw,bz,dz,a,b,c,e)',
                      'polynomial_identities_all_parameters': True,
                      'status': 'PASS', 'one_shift_relation_transition_det': str(determinant),
                      'inner_derivation_removal': 'PASS',
                      'as_regularity_or_external_normal_form_reverified': False}))


if __name__ == '__main__':
    main()
