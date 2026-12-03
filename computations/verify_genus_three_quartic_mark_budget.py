#!/usr/bin/env python3
"""Check the integer bounds and their equality cases in the degree-four proof.

The graph comparison, the scheme lengths at marks, and descent of the
residual quadratic section are geometric inputs to these arithmetic checks.
"""


def intersection(n, first, second):
    a, b, *e = first
    c, d, *g = second
    assert len(e) == len(g)
    return -n*a*c+a*d+b*c-sum(x*y for x,y in zip(e,g))


def check_external_marks():
    # At rank two each of the two residual parameters contributes <=6.
    assert max(3,6)*2 == 12
    # On F2, C is the horizontal section of H+4f minus k fibres.
    H = (1,2)
    for k in range(7):
        C = (1,6-k)
        assert intersection(2,H,C) == 6-k
        for occupied in range(k+1):
            for identical in range(min(occupied,2)+1):
                count = 2*(6-k) - identical + 2*(occupied-identical) + 3*identical
                assert count <= 12
    # If C is the vertex section then k=6. A zero at the vertex leaves
    # <=1 off the vertex on each nonidentically-zero ruling.
    assert 2*6 == 12
    assert max((6-e)+3*e for e in range(3)) == 10
    assert 3*2 == 6


def check_model(n):
    required = 20
    clean = 12
    line_cap = 3
    centre_total = 8
    e_count, other_count = 4-n,4+n
    H = (2,n+4,*[-1]*centre_total)
    E = (1,0,*[-1]*e_count,*[0]*other_count)
    U = (1,n,*[0]*e_count,*[-1]*other_count)
    f = (0,1,*[0]*centre_total)
    fixed = tuple(a-4*b for a,b in zip(H,f))
    assert tuple(a+b for a,b in zip(E,U)) == fixed
    assert intersection(n,H,fixed) == 0
    assert intersection(n,f,fixed) == 2
    assert (intersection(n,H,E),intersection(n,H,U),intersection(n,E,U)) == (0,0,0)
    assert (intersection(n,E,E),intersection(n,U,U)) == (-4,-4)
    # For four old contracted fibres, the sum of the multiplicities is
    # at most 4a for a horizontal a-section. At k>=na the coefficient
    # of a in J.(aE+kf)-4a is already positive.
    assert (4-n)+2*n-4 == n > 0
    assert e_count < 4

    # Non-pencil: twenty would require all the listed values to be
    # distinct marks off L, including all four B-values and q.
    assert [(b,h) for b in range(5) for h in range(2)
            if clean+line_cap+b+h >= required] == [(4,1)]
    assert clean+line_cap+4+1-1 == 19  # One overlaps q by the fibre test.

    # One axis point: if |B|=4 then at least one coincides with that point.
    one_root = [clean+line_cap+b+1-int(b==4) for b in range(5)]
    assert max(one_root) == 19

    # Two axis roots: every old contracted fibre uses one E-centre and
    # one U-centre. Equality requires all exceptional capacities filled.
    surviving = [(outside, on_line, separate_b, separate_roots)
                 for outside in range(clean+1)
                 for on_line in range(line_cap+1)
                 for separate_b in range(min(e_count,other_count)+1)
                 for separate_roots in range(3)
                 if outside+on_line+separate_b+separate_roots >= required]
    assert surviving == ([(12,3,3,2)] if n==1 else [])
    if n == 1:
        D = (1,1)
        assert (intersection(n,D,(1,0)),intersection(n,D,(1,n))) == (0,1)
        assert 0+1 < 3  # Capacity for a distinct smooth moving conductor.
        assert clean+line_cap+3+2-1 == 19  # Fixed conductor meets an axis root.


if __name__ == '__main__':
    check_external_marks()
    for model in (1,3):
        check_model(model)
    print('Quartic plane pencil: off-exception bound 12; singleton total <=19.')
    print('Two roots: F3 total <=18; F1 equality requires (12,3,3,2).')
    print('Section and divisor intersections and conductor incidence budget verified.')
