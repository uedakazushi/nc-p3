"""Branch points for a nodal quartic, a digon, a tacnode or a ribbon.

Use T=infinity, {P,Q}={0,1}. The monic polynomial of D_2 is
(X-a)*(X-b)-u/4. Exact rational coefficients are sufficient here.
"""
from fractions import Fraction as F
from typing import NamedTuple


class Configuration(NamedTuple):
    a: F
    b: F
    u: F

    def reflect(self):
        return Configuration(1-self.a, 1-self.b, self.u)

    def exchange(self):
        return Configuration(self.b, self.a, self.u)

    def divisor(self):
        """Linear and constant coefficients."""
        return -self.a-self.b, self.a*self.b-self.u/4

    def closed_point(self):
        """x,y,u,w of the reduced nodal closure."""
        k,s = 2-4*self.a, 2*self.b-1
        return k*k-2, s*s, self.u, self.u*k*s

    def cover(self):
        hits = int(self.a in (0,1))+int(self.b in (0,1))
        if self.a==self.b:
            return "four branches" if hits else "two elliptic curves"
        return ("smooth","one node","two nodes")[hits]

    def classification(self):
        if not self.u:
            raise ValueError("use quadric, resonant or quadrangle data at u=0")
        linear,constant = self.divisor()
        meet_p = constant==0
        meet_q = 1+linear+constant==0
        walsh = 2*self.a==1
        return Category(self.a in (0,1), self.b in (0,1),
                        1 if meet_p or meet_q else 2,
                        walsh, walsh and meet_p and meet_q)

    def directions(self):
        """Return beta,A,V of the cluster, using the chart with a!=1."""
        a,b,u = self if self.a!=1 else self.reflect()
        if not u:
            raise ValueError("no affine cluster at u=0")
        return a/(a-1), -4*(1-a)*(1-b)/u, 4*(1-a)*b/u


class Category(NamedTuple):
    parabolic: bool
    colliding: bool
    period: int
    walsh: bool
    reflection: bool


def rational(v):
    if not isinstance(v, (int,F)):
        raise ValueError("expected an exact rational number")
    return F(v)


def configuration(a,b,u):
    return Configuration(*map(rational,(a,b,u)))


def from_cluster(beta,A,V):
    beta,A,V = map(rational,(beta,A,V))
    if beta==1 or A==V:
        raise ValueError("degenerate maps or non-AS cluster")
    return configuration(beta/(beta-1),V/(V-A),4/((1-beta)*(V-A)))


def from_node(q,p,n):
    """q^4=D in the digon coordinates of nodal_digon_limits.tex."""
    q,p,n = map(rational,(q,p,n))
    if not q or q**4==1 or p*n==1:
        raise ValueError("invalid nodal parameters")
    beta = ((q*q-1)/(q*q+1))**2
    A = ((p-n)/(q-1/q))**2-1
    V = (((p+n)/(q+1/q))**2-1)/beta
    return from_cluster(beta,A,V)


def from_tacnode(t,h):
    return from_cluster(0,64*rational(t)**2-1,-64*rational(h))
