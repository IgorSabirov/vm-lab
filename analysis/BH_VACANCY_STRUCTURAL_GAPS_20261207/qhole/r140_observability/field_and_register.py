"""Exact checks on smooth radial pieces of the KG model and on the six-state register."""
import sympy as sp


def check_equal(value, expected):
    zero = sp.zeros(*value.shape) if isinstance(value, sp.MatrixBase) else 0
    if sp.simplify(value - expected) != zero:
        raise ValueError(f"symbolic identity failed: {value} vs {expected}")


def field_checks():
    # Hinge is treated by matching, not by pointwise differentiation at the kink.
    r = sp.symbols("r", positive=True)
    eps, omega = sp.symbols("epsilon omega", real=True)
    f = sp.Function("f", positive=True)(r)
    u = sp.Function("u", real=True)(r)
    def div(vector):
        return sp.diff(r**2 * vector, r) / r**2

    q0 = 2*omega*f**2
    amp_t = eps*u
    # On this slice: j=q_t=j_t=0 and A=f. Differentiate the exact current law.
    current_t = -sp.diff(q0,r) + 2*q0*sp.diff(f,r)/f
    current_tt = 2*q0*(sp.diff(amp_t,r)/f - sp.diff(f,r)*amp_t/f**2)
    B = div(q0*sp.diff(u/f,r))
    check_equal(current_t, 0)
    check_equal(current_tt, 2*eps*q0*sp.diff(u/f,r))
    check_equal(-div(current_tt), -2*eps*B)
    check_equal(B, 2*omega*(f*div(sp.diff(u,r))-u*div(sp.diff(f,r))))
    c = sp.symbols("c", real=True)
    check_equal(div(q0*sp.diff((u+c*f)/f,r)), B)
    v_plus, v_minus = sp.I*omega*f + amp_t, sp.I*omega*f - amp_t
    check_equal(sp.Abs(v_plus)**2, sp.Abs(v_minus)**2)
    radial_gradient, lap_f, lap_u = sp.symbols("f_r lap_f lap_u", real=True)
    check_equal(-2*sp.re(sp.conjugate(v_plus-v_minus)*radial_gradient), -4*eps*u*radial_gradient)
    # Independent KG route: q_t=2 Im(Phi* Laplacian(Phi)). Phi_tt is
    # initially real; the only imaginary term in q_ttt is 4 Im(Pi* Laplacian(Pi)).
    lap_v_plus = sp.I*omega*lap_f + eps*lap_u
    check_equal(4*sp.im(sp.conjugate(v_plus)*lap_v_plus),
                -4*eps*omega*(f*lap_u-u*lap_f))
    return {
        "assumptions": "flat slice, real u, positive regular f; pointwise on smooth radial pieces",
        "leading_order_if_coefficient_nonzero": {
            "energy_flux_difference": 0, "modulus_difference": 1, "interface_radius_difference": 1,
            "charge_current_difference": 2, "charge_density_difference": 3, "charge_density_variance": 6},
        "covariance_rank_upper_bound_two_preparations": 1,
        "charge_cubic_coefficient_plus_minus_in_units_of_epsilon_B": "-2/3",
        "radial_kernel_before_boundary_conditions": "u=c*f",
    }


def register_checks():
    # Column j is the image of basis state j in the ordered basis of REGISTER_PROOF.
    W = sp.Matrix([[1,0,0,1,0,0],[0,0,1,0,1,0],[0,1,0,0,0,1]])/sp.sqrt(2)
    S = sp.eye(6)[:, [2,0,1,4,5,3]]
    M = sp.eye(3)[:, [1,2,0]]
    Q = sp.diag(1,1,1,-1,-1,-1)
    P = W.T*W
    check_equal(W*S, M*W)
    check_equal(W*W.T, sp.eye(3))
    check_equal(W*Q*W.T, sp.zeros(3))
    check_equal(Q*P*Q, sp.eye(6)-P)
    check_equal(W*(-sp.I*Q)**2*W.T, -sp.eye(3))
    c = sp.Matrix([1,1,0])/sp.sqrt(2)
    c_star = sp.Matrix([1,sp.I,0])/sp.sqrt(2)
    overlap = (c.H*M*c)[0]
    check_equal(overlap, sp.Rational(1,2))
    check_equal((c_star.H*M*c_star)[0], -sp.I/2)
    angle = sp.pi*19/180
    return {
        "two_step_ADD_factor_WS_equals_MW": True,
        "compressed_Q_is_zero": True, "Q_exchanges_resolved_and_hidden_subspaces": True,
        "extra_gate_not_ADD": {
            "beta_degrees":19,
            "visible_after_n_coherent_steps_n_1_to_4":[round(float(sp.cos(n*angle)**2),12) for n in range(1,5)],
            "two_steps_both_visible_postselected":round(float(sp.cos(angle)**4),12),
            "two_steps_unread_intermediate_measurement_final_visible":
                round(float(sp.cos(angle)**4+sp.sin(angle)**4),12)},
        "H6_published_input_phi_zero_I2": str(-overlap/64),
        "H6_orientation_control_cstar_overlap": "-i/2",
    }
