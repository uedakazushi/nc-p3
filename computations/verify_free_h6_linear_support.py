#!/usr/bin/env python3
"""Exact two-point noncyclic locus on the linear free H6 chart."""
import sympy as sp
import verify_free_h6_vector_relations as relations


def verify():
    source = relations.source
    data = source.model('linear')
    A, B, C, D, E, F = data['variables']
    b, r, nu = source.b, source.rho, source.nu
    m = b+1
    frames = relations.vector_frames('linear', data)
    matrices = []
    for degree in (1, 2):
        _, powers, _, _ = source.relation_operator(data, degree, True)
        frame, _ = frames[degree]
        n = len(powers)
        monomials = sp.Matrix([sp.prod(data['variables'][k] for k in pp)
                                for pp in powers])
        evaluated = sp.Matrix.hstack(*[frame[:, i*n:(i+1)*n]*monomials
                                       for i in range(4)]).T
        matrices.append(evaluated)
    L = matrices[0]
    full = sp.Matrix.hstack(*matrices)
    zero = source.zero
    def minor(matrix, rr, cc):
        return matrix.extract(rr, cc).det()

    zero(minor(L, (0,1,2), (2,3,7))+b*F**3)
    zero(minor(L.subs(F,0), (0,2,3), (5,6,7))+b*E**3)
    affine = {F:0, E:0, D:1}
    N = L.subs(affine)
    zero(N.extract((0,), (1,3)))
    zero(minor(N, (1,2), (1,3))+1)
    zero(N[0,4]+C-m*r)
    zero(N[0,0]+m*B-C*r)
    affine.update({C:m*r, B:r*r})
    reduced_row = full[3,:]+r*full[2,:]+r*B*full[1,:]
    zero(reduced_row[4].subs(affine)-m*(A-nu*r))
    affine[A] = nu*r
    zero(full[0,:].subs(affine))
    zero(reduced_row.subs(affine))

    boundary = {D:0, E:0, F:0}
    zero(minor(L.subs(boundary), (1,2,3), (0,2,6))-m*C**3)
    boundary[C] = 0
    zero(minor(L.subs(boundary), (0,2,3), (0,1,5))+m*B**3)
    boundary.update({B:0, A:1})
    zero(full[:2,:].subs(boundary))
    zero(minor(L.subs(boundary), (2,3), (0,4))-m*m)
    print('linear: exact ranks two at PA and Q, larger elsewhere')


if __name__ == '__main__':
    verify()
