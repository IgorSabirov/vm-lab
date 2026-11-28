"""Symbolic initial jet of the Einstein tensor. Units c=1, kappa=8*pi*G."""
import json
import sympy as sp


def ricci(metric, coordinates, evaluate=lambda x: x):
    inv = metric.inv()
    dim = len(coordinates)
    def derivative(value, index):
        return sp.diff(value, coordinates[index])
    gamma = [[[sum(inv[k,l]*(derivative(metric[l,i],j) + derivative(metric[l,j],i)
                             - derivative(metric[i,j],l)) for l in range(dim))/2
               for j in range(dim)] for i in range(dim)] for k in range(dim)]
    def entry(i, j):
        value = 0
        for k in range(dim):
            value += evaluate(derivative(gamma[k][i][j],k) - derivative(gamma[k][i][k],j))
            value += sum(evaluate(gamma[k][i][j])*evaluate(gamma[l][k][l])
                         - evaluate(gamma[k][i][l])*evaluate(gamma[l][k][j]) for l in range(dim))
        return sp.simplify(value)
    return sp.Matrix(dim, dim, entry)


def audit():
    t,u,v,z,theta = sp.symbols('t u v z theta', real=True)
    b = sp.symbols('b', positive=True)
    H,X,Y,p,kappa,dp = sp.symbols('H X Y p kappa delta_p')
    sphere = sp.diag(1,sp.sin(theta)**2)
    assert sp.simplify(sp.trace(sphere.inv()*ricci(sphere,[theta,v]))) == 2
    a = 1+H*t+X*t**2/2
    c = 1+H*t+Y*t**2/2
    metric = sp.diag(-1, a**2*sp.exp(-2*z), a**2*sp.exp(2*z), b*c**2)
    initial = metric.subs(t,0)
    at_zero = lambda x: sp.sympify(x).subs(t,0)
    r = ricci(metric,[t,u,v,z],at_zero)
    scalar = sp.simplify(sp.trace(initial.inv()*r))
    einstein = sp.simplify(r-scalar*initial/2)
    assert einstein.is_diagonal()
    stress = [sp.simplify(einstein[0,0])] + [
        sp.simplify(einstein[i,i]/initial[i,i]) for i in (1,2,3)]
    static = [sp.simplify(g.subs({X:0,Y:0,H:0})) for g in stress]
    assert static == [-1/b,1/b,1/b,-1/b]
    assert sp.simplify(stress[0]-3*H**2+1/b) == 0
    acceleration = sp.solve([stress[1]-kappa*p,stress[3]-kappa*p],[X,Y])
    difference = {str(k): sp.simplify(expr.subs(p,p+dp)-expr) for k,expr in acceleration.items()}
    assert set(difference.values()) == {-kappa*dp/2}
    shift = sp.Matrix([[0,0,1],[1,0,0],[0,1,0]])
    full = sp.BlockMatrix([[sp.zeros(3),shift],[sp.eye(3),sp.zeros(3)]]).as_explicit()
    def step_spectrum(matrix):
        return sorted((2*sp.eye(matrix.rows)-matrix-matrix.T).eigenvals().items())
    assert step_spectrum(full) == [(0,1),(1,2),(3,2),(4,1)]
    assert step_spectrum(shift) == [(0,1),(3,2)]
    return {'unit_sphere_scalar':2,'static_R4':str(scalar.subs({X:0,Y:0,H:0})),
            'static_kappa_rho_p':list(map(str, static)),
            'longitudinal_kappa_null_contraction':str(static[0]+static[3]),
            'initial_kappa_rho_p':list(map(str,stress)),
            'directional_accelerations':{str(k):str(v) for k,v in acceleration.items()},
            'difference_same_rho_j_h_K':{k:str(v) for k,v in difference.items()},
            'full_step_spectrum':[[int(k),v] for k,v in step_spectrum(full)],
            'return_spectrum':[[int(k),v] for k,v in step_spectrum(shift)]}


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
