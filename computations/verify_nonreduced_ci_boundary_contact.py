"""Rank certificates on the square and rank-two tangency loci of four-quadric webs."""
from itertools import combinations_with_replacement
import numpy as np
from verify_finite_edge_contact_quartics import PRIME, plane_equations, reduce_mod, kernel, monomials


def main():
    terms = list(combinations_with_replacement(range(4),2))
    nodes = np.array([(1,i,j,k) for i in range(5) for j in range(5-i) for k in range(5-i-j)], dtype=np.int64)
    rng=np.random.default_rng(21205)
    for model in ['square','tangent']:
        qs=rng.integers(-5,6,size=(4,10))
        qs[0]=0
        if model=='square':
            qs[0,terms.index((0,0))]=1
        else:
            qs[0,terms.index((0,1))]=1
            qs[1]=0
            for ij in [(0,2),(1,3)]:qs[1,terms.index(ij)]=1
        basis=kernel(qs)
        m=np.zeros((6,4,4),dtype=np.int64)
        for row,(i,j) in enumerate(terms):m[:,i,j]=m[:,j,i]=basis[row]
        assert len(reduce_mod(monomials(nodes,4))[1]) == 35
        assert len(reduce_mod(plane_equations(m,nodes,nodes))[1]) == 125
        print(model, "boundary rank 125")


if __name__ == '__main__':
    main()
