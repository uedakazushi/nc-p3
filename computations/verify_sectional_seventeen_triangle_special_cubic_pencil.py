"""Check the special residual conic and tangent-cone cases on the rational flag."""
import sympy as sp
import verify_sectional_seventeen_matched_five_symmetric_flag_obstructions as flags

x,y = flags.x,flags.y
B,L = y-x*x,y-5*x
s1,s2,s12,tau1,tau2 = y-x,y-2*x,y-3*x+2,y-2*x+1,y-4*x+4
b1,b2 = flags.b1,flags.b2
tangents = [(b1,(1,2),1),(b2,(1,4),1)]
t = sp.Symbol('t')
for location, near, repeated in [(4,False,0),(-4,False,1),(-sp.Rational(1,3),False,2),
                                  (-1,False,3),(0,True,0)]:
    # location is the x coordinate on L. The three negative positions are the
    # intersections with tau2, tau1 and s12, in that order.
    jets = flags.values([flags.c,b1,b2])+tangents+[(flags.c,(1,0),1),(flags.c,(0,1),1)]
    jets += [(flags.c,(1,5),2)] if near else flags.values([(location,5*location)])
    system = flags.linear_system(3,jets)
    assert len(system) == 2
    K = next(z for z in system if sp.rem(z,B,y) != 0)
    def at(f,pt):
        return f.subs(dict(zip((x,y),pt)))
    def normalized(f):
        return sp.Poly(f,x,y,domain=sp.QQ).monic()
    polar = []
    for b,secant in [(b1,s1),(b2,s2)]:
        scale = at(K.diff(y),b)/at((L*B).diff(y),b)
        h = sp.expand(K-scale*L*B)
        assert sp.rem(h,secant,y) == 0
        polar.append(normalized(h))
    if repeated in (1,2):
        i = repeated-1
        assert polar[i] == normalized((s1,s2)[i]**2*(tau2,tau1)[i])
    assert (polar[0] == polar[1]) == (repeated == 3)
    if repeated == 3:
        assert polar[0] == normalized(s1*s2*s12)
    form = sp.Poly((K+t*L*B).subs(y,sp.Symbol('v')*x),x).nth(2)
    disc = sp.Poly(sp.discriminant(form,sp.Symbol('v')),t)
    assert disc.degree() == 2 and sp.gcd(disc,disc.diff()).degree() == int(near)
print("All reducible-cubic cases and both tangent-cone pencils verified.")
