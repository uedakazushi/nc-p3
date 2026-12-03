#!/usr/bin/env python3
"""Original five sections for the nodal T=1, (1,3) centre profile.

2026-12-03 / v1.  This is a new centre profile, not a specialization of
the (1,1) residual-mother formula.  Both allowed proximity patterns are
constructed from their original curvilinear ideals and their terminal
exceptional maps.  The extra proper point [1:lam] includes lam=0 on the
negative section.  No actual Frobenius window is asserted to exist.

The two pencil charts cover every base-point-free binary quadratic
pencil: eta_C=1, or eta_C=0 and eta_B=1.  Their discriminants must be
nonzero.  The only denominators of the constructed section frame are
powers of r, and in the chain pattern powers of beta.

``reduced_model`` also imposes the independently proved finite-duality
conditions: the pencil is centered to <U^2,V^2>, and det G is -r or
r/beta.  Its two matrix charts cover the entire allowed determinant locus.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

from cubic_cone_genus_two_attached_general import relation_operator, unit_on_chart

t, U, V = sp.symbols('t U V')
r, alpha, lam, beta = sp.symbols('r alpha lam beta')
g11, g12, g21, g22 = sp.symbols('g11 g12 g21 g22')
eta_A, eta_B = sp.symbols('eta_A eta_B')
Y = sp.symbols('a b c d e')


def zero(value):
    if isinstance(value, sp.MatrixBase):
        assert all(sp.cancel(entry) == 0 for entry in value)
    else:
        assert sp.cancel(value) == 0, sp.factor(value)


def coefficients(f):
    p = sp.Poly(f, t, U, V)
    return sp.Matrix([p.coeff_monomial(t**i * U**2) for i in range(2)]
        + [p.coeff_monomial(t**i * U*V) for i in range(4)]
        + [p.coeff_monomial(t**i * V**2) for i in range(6)])


def model(pattern='separate', pencil='constant', verify=True):
    """Return an exact H5 and original constraints for one of four charts.

    separate: I_a=(U-alpha*t,t^2), plus the proper point [1:lam].
    chain:    I_a=(t-beta*U^2,U^3), with beta nonzero.
    constant: eta=(eta_A,eta_B,1), eta_B^2-eta_A != 0.
    mixed:    eta=(eta_A,1,0), a pencil whose discriminant is a unit.
    """
    if pattern not in ('separate', 'chain'):
        raise ValueError(pattern)
    if pencil not in ('constant', 'mixed'):
        raise ValueError(pencil)
    raw = sp.symbols('A0 A1 B0 B1 B2 B3 C0 C1 C2 C3 C4 C5')
    A = raw[0] + raw[1]*t
    B = sum(raw[2+i]*t**i for i in range(4))
    C = sum(raw[6+i]*t**i for i in range(6))
    raw_f = A*U**2 + B*U*V + C*V**2
    G = sp.Matrix([[g11, g12], [g21, g22]])
    det_G = g11*g22-g12*g21
    eta = sp.Matrix([[eta_A, eta_B, 1]]) if pencil == 'constant' else sp.Matrix([[eta_A, 1, 0]])
    discriminant = sp.factor(eta[1]**2-eta[0]*eta[2])

    if pattern == 'separate':
        terminal = sp.Matrix([raw[2], alpha**2*raw[0]+alpha*raw[3]+raw[8]])
        local_conditions = [raw[6], raw[11], raw[0]+lam*raw[2], raw[7]+alpha*raw[2]]
        six = [
            -lam*U**2+U*V-alpha*t*V**2+lam*alpha**2*t**2*V**2
                +g11*t**3*U*V+g21*t**4*V**2,
            t**2*V**2+g12*t**3*U*V+g22*t**4*V**2,
            t*U**2,
            t*U*V-alpha*t**2*V**2,
            t**2*U*V,
            t**3*V**2,
        ]
        if pencil == 'constant':
            eliminate, free_rows = 5, [2, 8, 1, 3, 4]
        else:
            eliminate, free_rows = 4, [2, 8, 1, 3, 9]
        expected_frame_minor = sp.Integer(1)
        units = (r, det_G, discriminant)
    else:
        terminal = sp.Matrix([raw[7], beta*raw[3]])
        local_conditions = [raw[6], raw[11], raw[2], raw[0]+beta*raw[7]]
        six = [
            t*V**2-beta*U**2+g11*t**3*U*V+g21*t**4*V**2,
            t*U*V/beta+g12*t**3*U*V+g22*t**4*V**2,
            t*U**2,
            t**2*U*V,
            t**2*V**2,
            t**3*V**2,
        ]
        if pencil == 'constant':
            eliminate, free_rows = 5, [7, 3, 1, 4, 8]
        else:
            eliminate, free_rows = 3, [7, 3, 1, 8, 9]
        expected_frame_minor = 1/beta
        units = (r, beta, det_G, discriminant)

    opposite_terminal = sp.Matrix([raw[5], raw[10]])
    joint_conditions = list(opposite_terminal-G*terminal)
    pencil_condition = (eta*sp.Matrix([A.subs(t, r), B.subs(t, r), C.subs(t, r)]))[0]
    conditions = sp.Matrix(local_conditions+joint_conditions+[pencil_condition])
    constraints = conditions.jacobian(raw)

    def pencil_functional(f):
        p = sp.Poly(f.subs(t, r), U, V)
        return sp.cancel((eta*sp.Matrix([p.coeff_monomial(U**2),
            p.coeff_monomial(U*V), p.coeff_monomial(V**2)]))[0])

    pivot = pencil_functional(six[eliminate])
    expected_pivot = r**3 if pencil == 'constant' else r**2
    inputs = [sp.cancel(f-pencil_functional(f)*six[eliminate]/pivot)
              for i, f in enumerate(six) if i != eliminate]
    frame = sp.Matrix.hstack(*[coefficients(f) for f in inputs])
    pivot_columns = [i for i in range(12) if i not in free_rows]
    constraint_minor = sp.factor(constraints[:, pivot_columns].det())
    frame_minor = sp.factor(frame[free_rows, :].det())
    old_kernel = [(t-r)*U, (1+t**3)*V, t*V, t**2*V]
    parameters = tuple(sorted(set().union(*(f.free_symbols for f in inputs))
                              -{t, U, V}, key=sp.default_sort_key))

    if verify:
        zero(pivot-expected_pivot)
        zero(frame_minor-expected_frame_minor)
        assert unit_on_chart(constraint_minor, units)
        assert unit_on_chart(frame_minor, units)
        zero(constraints*frame)
        six_frame = sp.Matrix.hstack(*[coefficients(f) for f in six])
        zero(constraints[:6, :]*six_frame)
        assert six_frame.rank() == 6
        # All three quadratic coefficients at the old double centre are free.
        evaluation_columns = (2, 4, 5) if pattern == 'separate' else (2, 3, 5)
        evaluation = sp.Matrix.hstack(*[
            sp.Matrix([sp.Poly(six[i].subs(t, r), U, V).coeff_monomial(mon)
                       for mon in (U**2, U*V, V**2)]) for i in evaluation_columns])
        zero(evaluation.det()-r**6)

        z, u_inf = sp.symbols('z u_inf')
        old_u = sp.symbols('U_old')
        for f in inputs:
            coeff = coefficients(f)
            replacement = dict(zip(raw, coeff))
            if pattern == 'separate':
                zero(sp.rem(sp.Poly(f.subs({U: alpha*t, V: 1}, simultaneous=True), t).as_expr(), t**2, t))
                zero(f.subs({t: 0, U: 1, V: lam}, simultaneous=True))
                lower = sp.Matrix([sp.diff(f, U).subs({t: 0, U: 0, V: 1}),
                    sp.Poly(f.subs({U: alpha*t, V: 1}, simultaneous=True), t).coeff_monomial(t**2)])
            else:
                zero(sp.rem(sp.Poly(f.subs({t: beta*U**2, V: 1}, simultaneous=True), U).as_expr(), U**3, U))
                lower = sp.Matrix([sp.diff(f, t).subs({t: 0, U: 0, V: 1}),
                    sp.Poly(f.subs({t: beta*U**2, V: 1}, simultaneous=True), U).coeff_monomial(U**3)])
            zero(lower-terminal.subs(replacement, simultaneous=True))
            at_infinity = sp.cancel(z**5*f.subs({t: 1/z, U: u_inf/z**2, V: 1}, simultaneous=True))
            assert sp.denom(at_infinity).free_symbols <= set(parameters)
            zero(at_infinity.subs({z: 0, u_inf: 0}, simultaneous=True))
            upper = sp.Matrix([sp.diff(at_infinity, u_inf).subs({z: 0, u_inf: 0}, simultaneous=True),
                               sp.diff(at_infinity, z).subs({z: 0, u_inf: 0}, simultaneous=True)])
            zero(upper-G*lower)
            zero(pencil_functional(f))
            # Undo the elementary transformation: genuine original F3 sections.
            original = sp.cancel((t-r)**2*f.subs(U, old_u/(t-r)))
            original_poly = sp.Poly(original, old_u, V)
            assert sp.Poly(original_poly.coeff_monomial(old_u**2), t).degree() <= 1
            assert sp.Poly(original_poly.coeff_monomial(old_u*V), t).degree() <= 4
            assert sp.Poly(original_poly.coeff_monomial(V**2), t).degree() <= 7
            for derivative in (original, sp.diff(original, t), sp.diff(original, old_u)):
                zero(derivative.subs({t: r, old_u: 0, V: 1}, simultaneous=True))

    return dict(kind='node_one_three', pattern=pattern, pencil=pencil, r=r,
        variables=Y, source_variables=(t, U, V), parameters=parameters,
        unit_factors=units, inputs=inputs, six_sections=six, old_kernel=old_kernel,
        raw_variables=raw, raw_input=raw_f, constraints=constraints,
        coefficient_frame=frame, constraint_columns=pivot_columns,
        constraint_minor=constraint_minor, free_coefficient_rows=free_rows,
        frame_minor=frame_minor, terminal_jet=terminal,
        opposite_terminal_jet=opposite_terminal, joint_matrix=G,
        quadratic_pencil_functional=eta, quadratic_pencil_discriminant=discriminant,
        pencil_pivot=pivot)


def reduced_model(pattern='separate', matrix_chart='g11', verify=True):
    """Finite-duality-reduced original H5, with all determinant boundaries.

    g11 chart: g11 != 0, eliminate g22.
    g12 chart: g12 != 0, eliminate g21, retaining g11=0.
    These cover every invertible G. No eigenvalue difference is inverted.
    """
    if matrix_chart not in ('g11', 'g12'):
        raise ValueError(matrix_chart)
    data = model(pattern, 'mixed', verify=verify)
    target_determinant = -r if pattern == 'separate' else r/beta
    substitution = {eta_A: 0}
    if matrix_chart == 'g11':
        substitution[g22] = (target_determinant+g12*g21)/g11
        matrix_unit = g11
    else:
        substitution[g21] = (g11*g22-target_determinant)/g12
        matrix_unit = g12
    for key in ('inputs', 'six_sections'):
        data[key] = [sp.cancel(f.subs(substitution, simultaneous=True)) for f in data[key]]
    for key in ('constraints', 'coefficient_frame', 'joint_matrix',
                'quadratic_pencil_functional'):
        data[key] = data[key].subs(substitution, simultaneous=True).applyfunc(sp.cancel)
    data['parameters'] = tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
                                      -{t, U, V}, key=sp.default_sort_key))
    data['unit_factors'] = ((r, matrix_unit) if pattern == 'separate'
                            else (r, beta, matrix_unit))
    data['residue_reduced'] = True
    data['matrix_chart'] = matrix_chart
    data['necessary_joint_determinant'] = target_determinant
    data['parameter_substitution'] = substitution
    if verify:
        zero(data['joint_matrix'].det()-target_determinant)
        zero(data['constraints']*data['coefficient_frame'])
        zero(data['constraints'][:, data['constraint_columns']].det()-data['constraint_minor'])
        zero(data['coefficient_frame'][data['free_coefficient_rows'], :].det()-data['frame_minor'])
        for f in data['inputs']:
            p = sp.Poly(f, t, U, V)
            assert all(unit_on_chart(sp.denom(sp.cancel(coefficient)), data['unit_factors'])
                       for coefficient in p.coeffs())
            zero(sp.Poly(f.subs(t, r), U, V).coeff_monomial(U*V))
    return data


def normalized_model(pattern='chain', joint='general', matrix_chart='g11', verify=True):
    """Use the additional fibre scaling without deleting any geometric stratum.

    chain: beta=1, using an algebraic square root of 1/beta.
    separate, nontriangular: g12=1; its original nonzero value is absorbed
        into alpha and lam by the proved fibre scaling.
    triangular: g12=0, using the g11 chart (g11 is then automatically a unit).
    For a general chain the two matrix charts still cover all G; a
    nontriangular chain uses the g12 chart but retains its nonzero g12.
    """
    if joint not in ('general', 'nontriangular', 'triangular'):
        raise ValueError(joint)
    if joint == 'nontriangular':
        matrix_chart = 'g12'
    elif joint == 'triangular':
        matrix_chart = 'g11'
    data = reduced_model(pattern, matrix_chart, verify=verify)
    substitution = {}
    if pattern == 'chain':
        substitution[beta] = 1
    if joint == 'triangular':
        substitution[g12] = 0
    elif joint == 'nontriangular' and pattern == 'separate':
        substitution[g12] = 1
    for key in ('inputs', 'six_sections'):
        data[key] = [sp.cancel(f.subs(substitution, simultaneous=True)) for f in data[key]]
    for key in ('constraints', 'coefficient_frame', 'joint_matrix',
                'quadratic_pencil_functional', 'terminal_jet'):
        data[key] = data[key].subs(substitution, simultaneous=True).applyfunc(sp.cancel)
    for key in ('constraint_minor', 'frame_minor', 'necessary_joint_determinant'):
        data[key] = sp.cancel(data[key].subs(substitution, simultaneous=True))
    units = [sp.cancel(unit.subs(substitution, simultaneous=True)) for unit in data['unit_factors']]
    data['unit_factors'] = tuple(unit for unit in units if not unit.is_number)
    data['parameters'] = tuple(sorted(set().union(*(f.free_symbols for f in data['inputs']))
                                      -{t, U, V}, key=sp.default_sort_key))
    data['joint'] = joint
    data['fibre_scaling_normalized'] = pattern == 'chain' or joint == 'nontriangular'
    data['normalization_substitution'] = substitution
    if verify:
        zero(data['constraints']*data['coefficient_frame'])
        zero(data['joint_matrix'].det()-data['necessary_joint_determinant'])
        zero(data['constraints'][:, data['constraint_columns']].det()-data['constraint_minor'])
        zero(data['coefficient_frame'][data['free_coefficient_rows'], :].det()-data['frame_minor'])
    return data


def verify_all(include_reduced=False):
    results = {}
    for pattern in ('separate', 'chain'):
        for pencil in ('constant', 'mixed'):
            data = model(pattern, pencil)
            key = pattern+'_'+pencil
            results[key] = dict(original_F2_space_dimension=12,
                after_fixed_cluster_dimension=8, after_joint_dimension=6,
                final_dimension=5, constraint_shape=list(data['constraints'].shape),
                constraint_minor=str(data['constraint_minor']),
                frame_minor=str(data['frame_minor']),
                pencil_pivot=str(data['pencil_pivot']),
                pencil_discriminant=str(data['quadratic_pencil_discriminant']),
                original_cluster_conditions=True, terminal_blowup_jets=True,
                infinity_joint_jet=True, original_F3_double_vanishing=True,
                proper_point_on_negative_section_retained=pattern == 'separate',
                actual_window_existence_asserted=False)
            print(key, 'exact H5 PASS;', 'constraint minor', data['constraint_minor'],
                  'frame minor', data['frame_minor'], flush=True)
    if include_reduced:
        for pattern in ('separate', 'chain'):
            for matrix_chart in ('g11', 'g12'):
                data = reduced_model(pattern, matrix_chart)
                key = pattern+'_reduced_'+matrix_chart
                results[key] = dict(final_dimension=5,
                    joint_determinant=str(data['necessary_joint_determinant']),
                    centered_pencil=['U^2', 'V^2'],
                    parameters=list(map(str, data['parameters'])),
                    units=list(map(str, data['unit_factors'])),
                    constraint_minor=str(data['constraint_minor']),
                    frame_minor=str(data['frame_minor']),
                    original_kernel_of_seven_conditions=True,
                    matrix_chart_preserves_all_allowed_boundary_values=True)
                print(key, 'finite-duality-reduced H5 PASS', flush=True)
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', type=Path)
    parser.add_argument('--reduced', action='store_true', help='also verify all four finite-duality-reduced charts')
    args = parser.parse_args()
    result = verify_all(include_reduced=args.reduced)
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
