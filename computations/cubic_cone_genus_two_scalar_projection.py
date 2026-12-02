"""Small projected-support certificates for the fixed scalar gluing lines.

2026-12-02 / v1.  Reuses the scalar minor map and the Jordan exact polynomial
rank helper.  No scratch file or expanded determinant is an input.

The caller certifies, on its stated open set, that V=ker(Z) has dimension
10/11 and V intersect (QQ[lambda]^8 tensor E) has dimension four.  This helper
then verifies support in E using the projected 84 by 21/28 minor map and a
34 by 3 linear lift map.  It returns the additional exceptional polynomials.
"""
from itertools import combinations, combinations_with_replacement
import sympy as s
import verify_cubic_cone_genus_two_joint_polar_scalar as scalar
import verify_cubic_cone_genus_two_joint_jordan as jordan

L = scalar.LAM


def check_projected_support(kind, Z, frame, E):
    """Check all polynomial identities and exact selected-minor gcds.

    ``frame`` has one 8 by 5 tensor, in row-major order, in each row.
    It is the low-degree frame fixed in the scalar uniform certificate.
    The generic rank bounds for Z and its restriction to E are supplied
    by the caller; no specialization is used here as a rank upper bound.
    """
    assert kind in ('node', 'cusp')
    frame = s.Matrix(frame)
    dimension = 10 if kind == 'node' else 11
    quotient_dimension = dimension - 4
    assert frame.shape == (dimension, 40) and Z.shape == (34, 40)
    jordan.zero_product(Z, frame.T)

    # C = E + <f0,f1,f2>, with a polynomial splitting valid at every value.
    # E's two original rows are B+2D and -B-D.
    B = (s.Matrix([[1+8*L, 2, 4, 0, 0]]) if kind == 'node'
         else s.Matrix([[1+2*L, 4, 8, 0, 0]]))
    coefficient = s.Rational(1, 2)-3*L if kind == 'node' else (3+2*L)/4
    D = s.Matrix([[0, 0, 0, coefficient, -1]])
    assert (E - (B+2*D).col_join(-B-D)).applyfunc(s.expand).is_zero_matrix
    P = s.Matrix([[1, 0, 0], [-B[0]/B[1], -2, 0], [0, 1, 0],
                  [0, 0, 1], [0, 0, coefficient]])
    jordan.zero_product(E, P)
    assert P.extract([0, 2, 3], [0, 1, 2]) == s.eye(3)
    assert E.extract([0, 1], [1, 4]).det() in (-2, -4)
    lift_q = s.Matrix([[0, 0, 0, 1, 0]])
    assert lift_q*P == s.Matrix([[0, 0, 1]])

    tensors = [s.Matrix(8, 5, list(frame.row(i))) for i in range(dimension)]
    indices = [0, 4, 5, 7, 8, 9] + ([10] if kind == 'cusp' else [])
    projected = [(tensors[i]*P).applyfunc(s.expand) for i in indices]
    assert len(projected) == quotient_dimension
    M = scalar.minors_matrix(projected)
    pairs = list(combinations_with_replacement(range(quotient_dimension), 2))
    assert M.shape == (84, len(pairs))

    # A six-column calculation recovers the square generating ker(mu_Q).
    # The identity against the ENTIRE matrix M is checked below.
    first_pairs = list(combinations_with_replacement(range(3), 2))
    columns = [pairs.index(pair) for pair in first_pairs]
    small_kernel = M[:, columns].to_DM().nullspace().to_Matrix()
    assert small_kernel.shape == (1, 6)
    coefficients = jordan.primitive(list(small_kernel.row(0)))
    square = s.zeros(3)
    for (i, j), value in zip(first_pairs, coefficients):
        square[i, j] = square[j, i] = value
    assert all(s.expand(square.extract(rows, cols).det()) == 0
               for rows in combinations(range(3), 2)
               for cols in combinations(range(3), 2))
    column = next(i for i in range(3) if any(square[:, i]))
    coordinates = jordan.primitive(list(square[:, column])) + [0]*(quotient_dimension-3)
    assert s.Poly(s.gcd(coordinates), L).degree() == 0
    square_coordinates = s.Matrix([coordinates[i]*coordinates[j] for i, j in pairs])
    jordan.zero_product(M, square_coordinates)

    unique_tensor = sum((coefficient*tensor for coefficient, tensor
                         in zip(coordinates, projected)), s.zeros(8, 3))
    unique_tensor = unique_tensor.applyfunc(s.expand)
    assert unique_tensor[:, :2].is_zero_matrix
    assert any(unique_tensor[:, 2])
    b = s.Matrix(jordan.primitive(list(unique_tensor[:, 2])))
    assert s.Poly(s.gcd(list(b)), L).degree() == 0

    # Rank >= dim Sym^2(Q)-1, together with the nonzero square above, gives
    # ker(mu_Q)=k*(b tensor q)^2.  The same bound also forces the chosen
    # quotient vectors to remain independent: Sym^2 of a smaller space has
    # dimension strictly below the required rank.
    minor_rank = len(pairs)-1
    projected_gcd, projected_certificate = jordan.rank_gcd(M, minor_rank, trials=3)

    # The only possible non-E rank-one tensor is b tensor c with
    # c in E+<lift_q>.  The following linear map being injective excludes it.
    candidate = s.Matrix.hstack(*[(b*c).reshape(40, 1) for c in (B, D, lift_q)])
    Gamma = jordan.dm(Z).matmul(jordan.dm(candidate)).to_Matrix()
    lift_gcd, lift_certificate = jordan.rank_gcd(Gamma, 3, trials=40)

    exceptional = s.Poly(projected_gcd*lift_gcd, L).sqf_part().monic().as_expr()
    print(kind, 'projected-support minor gcd:', s.factor(projected_gcd), flush=True)
    print(kind, 'linear-lift minor gcd:', s.factor(lift_gcd), flush=True)
    return {
        'projected_tensor_indices': indices,
        'projected_dimension': quotient_dimension,
        'projected_minor_shape': list(M.shape),
        'projected_minor_rank': minor_rank,
        'projected_minor_gcd': str(s.factor(projected_gcd)),
        'projected_minor_certificate': projected_certificate,
        'unique_square_coordinates': [str(s.factor(q)) for q in coordinates],
        'unique_R_factor': [str(s.factor(q)) for q in b],
        'unique_C_mod_E_factor': [0, 0, 1],
        'linear_lift_shape': list(Gamma.shape),
        'linear_lift_gcd': str(s.factor(lift_gcd)),
        'linear_lift_certificate': lift_certificate,
        'additional_exception_polynomial': str(s.factor(exceptional)),
    }
