"""Build minimal presentations and conductor minors of two explicit normalized toric octics.

The lattice tests are independent algebra controls. They do not assume that a
toric surface is obtained from a four-finite regular window.
"""

from itertools import combinations, combinations_with_replacement
from math import gcd

import sympy as sp


def side(p, q, r):
    return (q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])


def vertex_word_terms(degree):
    return combinations_with_replacement(range(4), degree)


def times(term, variable):
    index, word = term
    return index, tuple(sorted((*word, variable)))


def example(vertices, genus):
    points = [(i,j) for i in range(5) for j in range(5)
              if all(side(p,vertices[(v+1)%4],(i,j)) >= 0 for v,p in enumerate(vertices))]
    extra = [p for p in points if p not in vertices]
    # Pick's formula, birationality of the vertex projection and all normalization generators.
    assert sum(side((0,0),p,vertices[(v+1)%4]) for v,p in enumerate(vertices)) == 8
    assert gcd(*(abs(side(*triple)) for triple in combinations(vertices, 3))) == 1
    assert len(extra) == 6-genus
    origins = [(0,0)] + extra
    variables = sp.symbols("a b c d")

    def image(term):
        i, word = term
        return tuple(origins[i][j]+sum(vertices[v][j] for v in word) for j in (0,1))

    def monomial(word):
        return sp.prod(variables[v] for v in word)

    relations = {}
    columns = []
    for n in (2,3):
        terms = [(i,word) for i in range(len(origins)) for word in vertex_word_terms(n-int(i!=0))]
        parent = {term:term for term in terms}

        def root(term):
            while parent[term] != term:
                term = parent[term]
            return term

        for left,right in relations.get(n-1,()):
            for v in range(4):
                parent[root(times(left,v))] = root(times(right,v))
        by_weight = {}
        relations[n] = []
        for term in terms:
            weight = image(term)
            representative = by_weight.setdefault(weight,term)
            if root(term) != root(representative):
                parent[root(term)] = root(representative)
                relations[n].append((term,representative))
                col = sp.zeros(len(origins),1)
                for sign,(i,word) in [(1,term),(-1,representative)]:
                    col[i] += sign*monomial(word)
                columns.append(col)
    assert (len(relations[2]),len(relations[3])) == (7-2*genus,genus)
    matrix = sp.Matrix.hstack(*columns)
    equation = sp.Poly(matrix.det(), *variables)
    assert equation.total_degree() == 8 and len(equation.terms()) == 2 and equation.is_irreducible
    minors = [(-1)**j*matrix.minor_submatrix(0,j).det() for j in range(matrix.cols)]
    identity = matrix*sp.Matrix(minors)-sp.Matrix([equation.as_expr()]+[0]*len(extra))
    assert all(sp.expand(v) == 0 for v in identity)
    assert sorted(sp.Poly(f,*variables).total_degree() for f in minors) == [5]*genus+[6]*(7-2*genus)

    # For each product of extra generators recover a quadratic expression only
    # involving a vertex and a degree-one generator. Verify it in the fraction field.
    deg_two = {(p[0]+q[0],p[1]+q[1]): (p,q) for p in vertices for q in points}
    adjugate = matrix.adjugate()
    row = next(adjugate[i,:] for i in range(matrix.rows) if adjugate[i,0] != 0)
    ratios = dict(zip(vertices, variables))
    ratios.update({p:row[i+1]/row[0] for i,p in enumerate(extra)})
    for p,q in combinations_with_replacement(extra,2):
        v,r = deg_two[p[0]+q[0],p[1]+q[1]]
        numerator = sp.fraction(sp.cancel(ratios[p]*ratios[q]-ratios[v]*ratios[r]))[0]
        assert sp.rem(numerator,equation.as_expr(),*variables) == 0
    print(f"PASS genus {genus}, determinant {equation.as_expr()}, relations {len(relations[2])}+{len(relations[3])}")


if __name__ == "__main__":
    example([(0,0),(1,0),(4,4),(0,1)],3)
    example([(0,0),(2,1),(3,4),(0,1)],2)
