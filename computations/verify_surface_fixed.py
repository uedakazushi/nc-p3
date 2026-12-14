"""Exact fixed ideals at the non-semisimple surface points over QQ."""
import sympy as s


def compare(equations, expected, variables):
    actual = s.groebner(equations, *variables, order='grevlex', domain=s.QQ)
    assert actual.is_zero_dimensional
    basis = actual.fglm('lex')
    target = s.groebner(expected, *variables, order='lex', domain=s.QQ)
    assert basis.polys == target.polys, basis


def plane(a, b):
    X, Y, t = s.symbols('x:4'), s.symbols('y:4'), s.symbols('t')
    H = s.Matrix([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
    M = s.Matrix([[0, 0, 0], [2*a, -a, 0], [3*a, 0, 0]])/3
    F = (M*(H**2).T - H.inv()*M.T)*H.inv().T
    C = s.Matrix([F[1, 2], F[2, 0], F[0, 1]])
    assert F == -F.T
    N = ((H**3).T.row_join(H.T*C)).col_join(s.Matrix([[0, 0, 0, 1]]))
    assert N == s.Matrix([[1, 0, 0, 0], [3, 1, 0, a],
                          [3, 3, 1, a], [0, 0, 0, 1]])
    pts = [s.Matrix([x, y, 1, t]) for x, y in zip(X, Y)]
    pts.append(N.inv()*pts[0])
    equations = [t**8]
    for (x, y, z, T), (u, v, w, U) in zip(pts, pts[1:]):
        equations.extend([T*u-U*x, T*v-U*y, T*w-U*z,
                          y*(w+v)-z*(v+u)-T*(2*a*v/3+a*w+b*U),
                          z*u-x*(w+v)+T*a*v/3, x*(v+u)-y*u-T*a*a*U/9])
    m = 2-a
    expected = [x-Y[0]**2+(m+2)*t**m for x in X]
    expected += [Y[i]-Y[0]-i*(m+1)*t**m for i in range(1, 4)]
    expected += [Y[0]**3, t*Y[0], t**(m+1)]
    compare(equations, expected, (*X, *Y[1:], Y[0], t))


def smooth_quadric():
    x, w, z = s.symbols('x w z')
    P = s.Matrix([[1, 1], [0, 1]])
    U = s.Matrix([[x, 1], [z, w]])
    q = U.det()
    V = P*((1+4*x)*U + 4*q*s.diag(1, -1))*P.inv()
    equations = [V[0]-V[1]*x, V[3]-V[1]*w, V[2]-V[1]*z,
                 q*(x+w), q*z, x**6, w**6, z**6]
    expected = [z-w*x-x**2/3, w**2-x**2, w*x**2, x**3]
    compare(equations, expected, (z, w, x))


plane(1, 0)
plane(0, 1)
smooth_quadric()
print('PASS: two plane Jordan ideals and the tangent line on a smooth quadric')
