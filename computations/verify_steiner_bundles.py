"""Bilinear systems for the general bundle and its exceptional locus."""
import sympy as sp

from steiner_bundles import (
    cyclic_web, incidence, normal_rank, prolongation, quantum, second_powers, spans_quintics, web_system,
)


def main():
    h = sp.Symbol('h')
    ch_u = sp.series(4*sp.exp(-h)-sp.exp(-2*h), h, 0, 4).removeO()
    ch_v = sp.series(4-sp.exp(2*h), h, 0, 4).removeO()
    assert ch_u + ch_v == sp.series(10-4*sp.exp(h), h, 0, 4).removeO()
    assert [f.coeff(h, 2) for f in (ch_u, ch_v)] == [0, -2]
    print("Chern characters of U and V:", ch_u, ch_v)

    for q in (1, 2, 3, sp.Rational(1, 2)):
        system = quantum(q)
        assert prolongation(system).to_DM().rank() == 80
        assert incidence(system, [m.T for m in system]) == (20, 4)
    print("4 quantum systems: nullity zero, adjacent after transposition.")
    for t in (0, 1, -2, 3):
        web = cyclic_web(t)
        assert spans_quintics(web)
        system = web_system(web)
        assert prolongation(system).to_DM().rank() == 79
        assert normal_rank(system) == 21
        assert second_powers(system) == (4, 0)
        assert incidence(system, system) == (20, 4)
    print("4 webs: base point free, nullity one, normal rank 21, self-adjacent.")
    assert second_powers(quantum(1)) == (0, 4)
    assert second_powers(quantum(2)) == (0, 0)
    system = quantum(1)
    system[-1][3, 2] = 2
    assert second_powers(system) == (0, 2)
    print("The alternating overlap dimensions include 4, 0 and the sharp value 2.")
    assert not spans_quintics(cyclic_web(sp.Rational(-1, 2)))
    print("Web through [1:1:1:1] excluded.")


if __name__ == "__main__":
    main()
