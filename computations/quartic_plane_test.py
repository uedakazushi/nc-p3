"""Three-dimensional plane restrictions on a rank-six first cut over Q(parameters)."""
from sympy import Matrix, eye, kronecker_product


def plane_check(cut, projection=None):
    assert cut.shape == (16, 16)
    if projection is None:
        # At generic rank six, solve [v, V] in the column plane.
        rows = cut.T.to_DM().to_field().nullspace().to_Matrix()
        assert rows.rows == 10
        I = eye(4)
        equations = Matrix.vstack(*[
            rows * (kronecker_product(I, v) - kronecker_product(v, I))
            for v in I.columnspace()
        ])
        assert equations.to_DM().to_field().rank() == 3
    else:
        if isinstance(projection, int):
            projection = eye(4)[[i for i in range(4) if i != projection], :]
        assert projection.shape == (3, 4) and projection.rank() == 3
        image = kronecker_product(projection, projection) * cut
        assert image.to_DM().to_field().rank() == 3
