"""Check divisor, bundle-degree and local saturation calculations for the near cubic axis."""
from sympy import Matrix, eye, symbols


def product(x,y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))


def main():
    # Total-transform basis h, e_c, e_d, e_1, e_1', e_2, e_2', e_3, e_3'.
    basis = eye(9)
    h,c,d,b1,b1p,b2,b2p,b3,b3p = [basis.col(i) for i in range(9)]
    exceptional = c+d+b1+b1p+b2+b2p+b3+b3p
    H, K = 4*h-exceptional,-3*h+exceptional
    A,U,V = h-b3-b3p,d,c-d
    F = 3*h-2*c-d-b1-b1p-b2-b2p
    G = A+U
    assert H == F+G+V and product(F,F) == 0
    assert [product(A,U),product(A,V),product(U,V)] == [0,0,1]
    assert [product(H,A),product(H,U),product(F,A),product(F,U)] == [2,1,3,1]
    assert product(F+V,V) == -1 and product(K,G) == product(G,G) == -2
    chiG = -(product(K,G)+product(G,G))//2
    tautological = chiG-3+3  # pushforward O_G, then tensor O_R(1)
    incident,normal = 3*tautological+3, -product(K,G)+4-2
    defect_bound = 1+(3+1-2)
    assert (incident,normal,incident-normal-defect_bound) == (9,4,2)
    assert 7-2 == (2+1)+(1+1)

    # Five-row minor after splitting off the primitive three-column summand.
    t = symbols('t')
    w = symbols('w0:6')
    a,b,c,d = symbols('a b c d')
    matrix = Matrix([[1,0,0,w[0],w[1]], [0,1,0,w[2],w[3]], [0,0,t,w[4],w[5]],
                     [0,0,0,a,b], [0,0,0,c,d]])
    assert matrix.det() == t*(a*d-b*c) or (matrix.det()-t*(a*d-b*c)).expand() == 0
    print('Checked the degree-two obstruction bound and the five-row local minor.')


if __name__ == '__main__':
    main()
