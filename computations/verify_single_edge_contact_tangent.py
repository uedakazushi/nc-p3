"""Tangent ranks of the one-sided and common quartic conditions at four marked edges."""
from itertools import combinations, combinations_with_replacement

import numpy as np


from verify_finite_edge_contact_quartics import PRIME, kernel, monomials, reduce_mod
from verify_klein_elliptic_completion import rational_example

P = PRIME
MINORS = list(combinations(range(6), 4))
NODES = np.array([(1,i,j,k) for i in range(5) for j in range(5-i)
                  for k in range(5-i-j)], dtype=np.int64)
assert len(reduce_mod(monomials(NODES,4))[1]) == 35


def determinant3(m):
    a,b,c = (m[...,0,j] for j in range(3)); d,e,f = (m[...,1,j] for j in range(3))
    g,h,i = (m[...,2,j] for j in range(3))
    return (a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) % P


def inverse(square):
    size = len(square)
    reduced, pivots = reduce_mod(np.column_stack((square, np.eye(size, dtype=np.int64))))
    assert list(pivots) == list(range(size))
    return reduced[:,size:]


def cofactor_arrays(evaluations):
    """x, selected minor, global row, column for partial derivatives."""
    cofactors = np.zeros((len(evaluations),15,6,4), dtype=np.int64)
    for index, rows in enumerate(MINORS):
        for slot, row in enumerate(rows):
            other = [k for k in rows if k != row]
            for col in range(4):
                block = evaluations[:,other,:][:,:,[j for j in range(4) if j != col]]
                cofactors[:,index,row,col] = (-1)**(slot+col)*determinant3(block) % P
    return cofactors


def direct_minors(tensor):
    from verify_octic_double_defect_link_quartic import determinant_mod
    ev = np.einsum('mij,xi->xmj',tensor,NODES)%P
    return np.array([[determinant_mod(mat[list(rows)]) for rows in MINORS] for mat in ev])


class Orientation:
    def __init__(self, tensor):
        self.tensor = tensor
        ev = np.einsum('mij,xi->xmj', tensor, NODES)%P
        self.cof = cofactor_arrays(ev)
        self.minors = np.zeros((35,15), dtype=np.int64)
        for n,rows in enumerate(MINORS):
            self.minors[:,n] = np.sum(self.cof[:,n,rows[0],:]*ev[:,rows[0],:],axis=1)%P
        self.pivots = reduce_mod(self.minors.T)[1]
        assert len(self.pivots) == 15
        other = [j for j in range(35) if j not in self.pivots]
        self.pivot_inverse = inverse(self.minors[self.pivots])
        self.ann = np.eye(35,dtype=np.int64)[other]
        self.ann[:,self.pivots] = -self.minors[other] @ self.pivot_inverse %P
        assert not np.any(self.ann @ self.minors %P)
        self.values = np.einsum('xmj,yj->yxm',ev,NODES)%P
        self.quartics = monomials(self.values,4)
        self.contact = (self.ann @ self.quartics %P).reshape(-1,126)

    def differentiate(self, quartic):
        base = self.quartics @ quartic %P     # y, x
        coeff = base[:,self.pivots] @ self.pivot_inverse.T %P  # y, minor
        assert not np.any((base-coeff@self.minors.T)%P)
        triples = list(combinations_with_replacement(range(6),3))
        gradcoef = np.zeros((len(triples),6),dtype=np.int64)
        for c, word in zip(quartic,combinations_with_replacement(range(6),4)):
            for pos,a in enumerate(word):
                gradcoef[triples.index(word[:pos]+word[pos+1:]),a] += c
        grad = monomials(self.values,3) @ (gradcoef%P) %P
        dvalues = np.einsum('yxm,xi,yj->yxmij',grad,NODES,NODES)%P
        evaluated_cofactors = np.einsum('yr,xrmj->yxmj',coeff,self.cof)%P
        correction = np.einsum('yxmj,xi->yxmij',evaluated_cofactors,NODES)%P
        diff = (self.ann @ ((dvalues-correction)%P).reshape(35,35,96) %P).reshape(700,96)
        # Independent directional check: ordinary interpolation of a scalar-
        # parameter quartic polynomial whose t coefficient is the derivative.
        direction = np.random.default_rng(45128).integers(0,P,size=(6,4,4))
        interpolation = np.zeros(700,dtype=np.int64)
        for t,w in enumerate((-25,48,-36,16,-3)):
            test = (self.tensor+t*direction)%P
            vals = np.einsum('mij,xi,yj->yxm',test,NODES,NODES)%P
            residual = (monomials(vals,4) @ quartic - coeff @ direct_minors(test).T)%P
            interpolation += w*(residual @ self.ann.T %P).ravel()
        assert np.array_equal(interpolation*pow(12,-1,P)%P, diff @ direction.ravel()%P)
        return diff


def quotient_obstruction_system(contact, derivatives):
    """Project several derivatives through one fixed cokernel chart over GF(P).

    No rank-125 or one-dimensional-kernel assumption is used here. Keeping
    the same image complement for every derivative preserves linear pencils.
    """
    contact = np.asarray(contact, dtype=np.int64) % P
    derivatives = [np.asarray(d, dtype=np.int64) % P for d in derivatives]
    columns = reduce_mod(contact)[1]
    image = contact[:,columns]
    rows = reduce_mod(image.T)[1]
    pivot_inverse = inverse(image[rows])
    assert not np.any((contact-image @ (pivot_inverse @ contact[rows] %P)) %P)
    return [(derivative-image @ (pivot_inverse @ derivative[rows] %P)) %P
            for derivative in derivatives]


def quotient_obstructions(contact, derivative):
    (normal,) = quotient_obstruction_system(contact, [derivative])
    return normal, len(reduce_mod(normal)[1])


def common_contact_differential_system(basis):
    """All common-contact derivatives, for any kernel dimension, over GF(P).

    The output is modular linear algebra, not a characteristic-zero kernel
    certificate, a finite-edge certificate, or an AS recognition result.
    """
    basis = np.asarray(basis, dtype=np.int64) % P
    left = Orientation(basis)
    right = Orientation(basis.transpose(0,2,1))
    contact = np.vstack((left.contact, right.contact))
    quartics = kernel(contact)
    derivatives = []
    for j in range(quartics.shape[1]):
        dl = left.differentiate(quartics[:,j])
        dr = right.differentiate(quartics[:,j])
        dr = dr.reshape(700,6,4,4).transpose(0,1,3,2).reshape(700,96)
        derivatives.append(np.vstack((dl,dr)))
    normals = quotient_obstruction_system(contact, derivatives)
    gauge = gauge_directions(basis)
    assert all(not np.any(normal @ gauge %P) for normal in normals)
    return {'field': f'GF({P})', 'contact_rank': len(reduce_mod(contact)[1]),
            'quartics': quartics, 'normal_maps': normals,
            'gauge_rank': len(reduce_mod(gauge)[1])}


def gauge_directions(basis):
    result = []
    for factor,count in enumerate((6,4,4)):
        for i in range(count):
            for j in range(count):
                d = np.zeros_like(basis)
                np.moveaxis(d,factor,0)[i] = np.moveaxis(basis,factor,0)[j]
                result.append(d.ravel())
    return np.array(result).T


def check(basis):
    left = Orientation(basis); right = Orientation(basis.transpose(0,2,1))
    both = np.vstack((left.contact, right.contact))
    f = kernel(both)
    assert f.shape == (126,1)
    dl = left.differentiate(f[:,0]); dr = right.differentiate(f[:,0])
    dr = dr.reshape(700,6,4,4).transpose(0,1,3,2).reshape(700,96)
    l,rl = quotient_obstructions(left.contact,dl)
    r,rr = quotient_obstructions(right.contact,dr)
    c,rc = quotient_obstructions(both,np.vstack((dl,dr)))
    gauge = gauge_directions(basis)
    assert not np.any(c@gauge%P) and not np.any(l@gauge%P) and not np.any(r@gauge%P)
    separate = len(reduce_mod(np.vstack((l,r)))[1])
    return rl,rr,separate,rc,len(reduce_mod(gauge)[1])


def residue(value):
    return int(value.p)*pow(int(value.q),-1,P)%P


def check_slots(w, reverse):
    for i, mat in enumerate((w, reverse, w.T, reverse.T)):
        basis = np.array([[residue(c) for c in column] for column in mat.columnspace()],
                         dtype=np.int64).reshape(6,4,4)
        ranks = check(basis)
        assert ranks == (15,15,15,15,66)
        print('slot', i, 'left/right/separate/common/gauge ranks:', ranks, flush=True)


if __name__ == '__main__':
    from verify_unrestricted_doublet_deformations import exchange, symmetric_example
    w, opposite, reverse = rational_example()
    assert opposite.rank() == 16
    check_slots(w, reverse)
    r = symmetric_example()
    check_slots(r, exchange(r))
