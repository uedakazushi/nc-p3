#!/usr/bin/env python3
"""Verify the pendant square-map eigenforms and coordinate-plane contractions."""

from itertools import combinations_with_replacement

from sympy import Matrix, expand, symbols

from verify_fourteen_pendant_first_jet import A, B, C, EDGES, LAMBDA, VERTICES, square_images


def main():
    vectors, images = square_images()
    x1, y, z, w = coordinates = symbols("x1 y z w")
    x = x1 - w
    forms = (x*y, x*z, x*w + (w-y)*(w-z), z*(w-y), y*(w-z))
    basis = (1, 2, 4, 5)
    entries = tuple(combinations_with_replacement(range(4), 2))

    def pullback(form):
        matrix = Matrix(4, 4, lambda i, j: form.diff(coordinates[i], coordinates[j]) / 2)
        return expand(sum(
            (1 if i == j else 2)
            * sum(matrix.multiply_elementwise(images[tuple(sorted((basis[i], basis[j])))]))
            * coordinates[i] * coordinates[j] for i, j in entries
        ))

    for edge, coefficient, form in zip(EDGES, B, forms):
        for vertex in VERTICES:
            assert form.subs(dict(zip(coordinates, vectors[vertex]))) == 0
        for other in EDGES:
            v = vectors[other[0]] + vectors[other[1]]
            assert form.subs(dict(zip(coordinates, v))) == (edge == other)
        assert pullback(form) == expand(coefficient * form)

    assert pullback(y*z) == expand(
        LAMBDA[2]*y*z
        + (LAMBDA[2] + 2*C[3] - B[3])*forms[3]
        + (LAMBDA[2] + 2*A[4] - B[4])*forms[4]
    )
    assert pullback(-x*w) == expand(
        -LAMBDA[4]*x*w + (LAMBDA[4] + 2*C[2] - B[2])*forms[2]
    )
    scale_x1 = LAMBDA[0] + 2*A[2] - B[2]
    scale_x5 = LAMBDA[4] + 2*C[2] - B[2]
    scale_y2 = LAMBDA[1] + 2*A[3] - B[3]
    scale_y3 = LAMBDA[2] + 2*C[3] - B[3]
    scale_z3 = LAMBDA[2] + 2*A[4] - B[4]
    scale_z4 = LAMBDA[3] + 2*C[4] - B[4]
    for form, missing, expected in (
        (x, (2, 4), [scale_x1, 0, 0, -scale_x5]),
        (y, (4, 5), [scale_y3, scale_y2 + scale_y3, scale_y3, scale_y3]),
        (z, (2, 5), [scale_z3, scale_z3, scale_z3 + scale_z4, scale_z3]),
        (w-y, (1, 3), [B[0] - B[2], 2*C[0], 0, -2*C[2]]),
        (w-z, (1, 3), [B[1] - B[2], 0, 2*C[1], -2*C[2]]),
    ):
        normal = Matrix([[form.diff(c) for c in coordinates]])
        assert [expand(v) for v in 2 * normal * images[missing]] == expected
    print("Verified five mixed eigenforms, two anchor rows, and five plane contractions.")


if __name__ == "__main__":
    main()
