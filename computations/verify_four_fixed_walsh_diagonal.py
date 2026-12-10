#!/usr/bin/env python3
"""A full rational theta-family of two Walsh AS completions.

All theta*(theta^2-1) nonzero are covered, including theta^2=-1.
The all-degree AS input is the existing Walsh signed-square theorem.
The finite-window checks at theta=5 certify that anchor's smoothness only.
"""
import json
import sympy as s

from verify_external_four_fixed_completion import WORDS, INDEX, A, B, universal_cross_space
from verify_external_finite_window import certificate as finite_certificate
from verify_external_four_fixed_frame import verify as frame_certificate


def model(theta):
    q = s.diag(1, 1, -1, 1, -1, 1)
    k = s.Matrix([[0, 0, 0, 1, 0, -1], [0, -theta, 0, 0, 1, 0],
                  [theta, 0, -1, 0, 0, 0], [0, 0, 0, -1, 0, 1],
                  [0, 1, 0, 0, -theta, 0], [-1, 0, theta, 0, 0, 0]])
    z0 = s.Matrix([[0, 0, 0, -theta, 0, -theta], [0, 1, 0, 0, -theta, 0],
                   [1, 0, -theta, 0, 0, 0], [0, 0, 0, -theta, 0, -theta],
                   [0, -theta, 0, 0, 1, 0], [-theta, 0, 1, 0, 0, 0]])
    z1 = s.Matrix([[0, 0, 0, 0, 0, 0], [-1, 0, 0, 0, 0, 0],
                   [0, 1, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0],
                   [0, 0, 1, 0, 0, 0], [0, 0, 0, 0, -1, 0]])
    return q, k, z0, z1


def top_tensor(q, k, z):
    c = k/2+z
    e = c.T*q*c
    m = s.zeros(16)
    for rows, cols, data in [(A, A, q.inv()), (A, B, c), (B, A, c.T), (B, B, e)]:
        for i, row in enumerate(rows):
            for j, col in enumerate(cols):
                m[row, col] = data[i, j]
    return [s.cancel(v) for v in m]


def certificate():
    theta, u, v = s.symbols('theta u v')
    q, k, z0, z1 = model(theta)
    cross, zeros = universal_cross_space()
    basis = s.Matrix.hstack(*(s.Matrix(list(z)) for z in cross))
    for z in [z0, z1]:
        assert s.linsolve((basis, s.Matrix(list(z)))) != s.EmptySet
        assert (k.T*q*z+z.T*q*k).applyfunc(s.expand) == s.zeros(6)
    assert z0[1, 1] == 1 and z1[1, 1] == 0 and z1[1, 0] == -1
    linear = s.Matrix.hstack(*(s.Matrix(list(k.T*q*z+z.T*q*k)) for z in cross))
    rows = [0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 11, 14, 15, 17, 22, 29]
    minor = linear.extract(rows, range(16)).det(method='domain-ge')
    assert s.expand(minor-8*theta**3*(theta**2-1)**3) == 0
    z = u*z0+v*z1
    e = k.T*q*k/4+z.T*q*z
    equations = [s.expand(e[i, j]) for i, j in zeros]
    assert equations == [0, 0, 2*theta*u*v, 2*theta*u*v, 0, 0, 0, 0,
                         2*theta**2*u**2-s.Rational(1, 2)]
    assert s.expand(2*theta*u*equations[2]-2*v*equations[-1]) == v
    w = top_tensor(q, k, z0/(2*theta))
    gamma = (theta**2-1)/(2*theta)
    eta = (theta**2+1)/(2*theta)
    matrix = s.Matrix([[s.I/gamma, -1/gamma, 0], [0, -1, -1],
                       [s.I/gamma, eta/gamma, 1]])
    # Choose rho^2=gamma. Each relevant product has an even rho exponent,
    # so full equality is checked over Q(i)(theta), without choosing branches.
    factors = [[-s.I, -s.I, s.I, s.I], [s.I, -s.I, -1, 1],
               [-s.I, -s.I, 1, 1], [-1, 1, -1, 1]]
    powers = [[-1, -3, -2, -2], [1, -1, 0, 0],
              [1, -1, 0, 0], [1, -1, 0, 0]]
    reconstructed = [s.S.Zero]*256
    for i in range(4):
        for b in range(1, 4):
            for ee in range(1, 4):
                word = (i, i ^ b, i ^ b ^ ee, i ^ ee)
                exponent = sum(powers[j][word[j]] for j in range(4))
                assert exponent % 2 == 0
                scale = s.prod(factors[j][word[j]] for j in range(4))*gamma**(exponent//2)
                reconstructed[INDEX[word]] = ((-1)**((i >> 1)*((b ^ ee) & 1))
                                               * matrix[b-1, ee-1]/scale)
    assert all(s.cancel(a-b) == 0 for a, b in zip(w, reconstructed))
    signed = s.Matrix(3, 3, lambda i, j:
        (-1)**(((int(i)+1) ^ (int(j)+1)).bit_count())*matrix[i, j]**2)
    assert (signed*s.ones(3, 1)).applyfunc(s.cancel) == s.zeros(3, 1)
    assert (s.ones(1, 3)*signed).applyfunc(s.cancel) == s.zeros(1, 3)
    assert s.cancel(signed.extract([0, 1], [0, 2]).det()-1/gamma**2) == 0
    other = top_tensor(q, k, -z0/(2*theta))
    assert all(s.cancel(other[INDEX[word]]-(-1)**word.count(0)
                        * w[INDEX[word[2], word[1], word[0], word[3]]]) == 0
               for word in WORDS)
    # P02 transforms the Walsh matrix by a signed transpose; its signed-square
    # matrix is transposed, so it preserves the entire Walsh AS family.
    for i in range(4):
        for b in range(1, 4):
            for ee in range(1, 4):
                assert ((-1)**(((i ^ b ^ ee) >> 1)*((b ^ ee) & 1))
                        == (-1)**((i >> 1)*((b ^ ee) & 1))
                           * (-1)**(((b ^ ee) >> 1)*((b ^ ee) & 1)))
    anchor = [s.cancel(value.subs(theta, 5)) for value in w]
    prime = 97
    data = {'prime': prime, 'tensor': [int(s.numer(x))*pow(int(s.denom(x)), -1, prime)
                                      % prime for x in anchor]}
    finite = finite_certificate(data)
    frame = frame_certificate(data, {'tensor': list(map(str, anchor))}, 22)
    assert frame['positive_two_tangent_dimension'] == 38
    assert frame['four_fixed_frame_tangent_dimension'] == 14
    assert frame['exact_local_dimensions_mod_m2_m3_m4'] == [[1, 1, 1]]*4
    return {'status': 'PASS', 'coefficient_field': 'Q(theta), with a Walsh gauge over its algebraic closure',
            'units': 'theta*(theta^2-1)', 'kernel_minor': str(s.factor(minor)),
            'entire_completion_fiber': 'two reduced points u=+/-1/(2theta), v=0',
            'full_Walsh_gauge_identity': True, 'signed_square_rank': 2,
            'all_parameters_AS_input': 'existing Walsh signed-square criterion',
            'theta5_finite_window': finite, 'theta5_four_fixed_frame': frame,
            'scope': 'Both full-fiber completions are Walsh AS for every allowed theta. '
                     'Only theta=5 is asserted here to be a smooth76-dimensional anchor. '
                     'No CP/Walsh identification.'}


if __name__ == '__main__':
    print(json.dumps(certificate(), indent=2))
