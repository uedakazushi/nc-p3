"""Gauss evaluation on the cubic cone webs and a bad tangent net."""

import sympy as sp

if __package__:
    from .reflection_discriminant import S, X, Y, Z, cubic_cone
else:
    from reflection_discriminant import S, X, Y, Z, cubic_cone


def polar_check(mark):
    """Three distinct square-root maps over the same point of one quartic."""
    m = cubic_cone(-6, mark)
    variables = S, X, Y, Z
    point = dict(zip(variables, [1, 2, 4, 1]))
    gradient = sp.Matrix([m.det().diff(v).subs(point) for v in variables])
    matrix = m.subs(point)
    vector, = matrix.nullspace()
    values = sp.Matrix([(vector.T*m.diff(v)*vector)[0] for v in variables])
    if not any(gradient) or not any(values) or gradient.row_join(values).rank() != 1:
        raise ArithmeticError('The Gauss map does not agree with the kernel evaluation')
    return tuple(gradient), tuple(vector)


def tangent_net():
    """A node of the tangent cubic at which the corank test fails."""
    m = sp.Matrix([[S, Z, 0, 0], [Z, 0, X, Y], [0, X, Z, 0], [0, Y, 0, Z+X]])
    n = m[1:, 1:]
    return m, n


def tangent_values():
    m, n = tangent_net()
    vertex = {S: 1, X: 0, Y: 0, Z: 0}
    node = {X: 0, Y: 0, Z: 1}
    return (4 - m.subs(vertex).rank(), 3 - n.subs(node).rank(),
            sp.hessian(n.det(), (X, Y)).subs(node).rank())


if __name__ == '__main__':
    for choice in (0, 1, -6):
        print(choice, polar_check(choice))
    print('Coranks and transverse Hessian rank:', tangent_values())
