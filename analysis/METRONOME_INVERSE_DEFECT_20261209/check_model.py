"""Reproduce the mechanical readouts from the technical note (Python standard library)."""
import cmath
import json
import math


def bisect_root(fn, lower, upper):
    lo_value = fn(lower)
    assert lo_value * fn(upper) < 0
    for _ in range(65):
        mid = (lower + upper) / 2
        if fn(mid) == 0:
            return mid
        if lo_value * fn(mid) < 0:
            upper = mid
        else:
            lower, lo_value = mid, fn(mid)
    return (lower + upper) / 2


def response(s, omega=0.5, board_spring=0.3):
    # m=M=1, damping forces 0.2 and 0.1, reciprocal coupling h=0.1.
    bright = 1 / complex(1+s-omega**2, 0.2*omega)
    return 1 / (complex(board_spring-omega**2, 0.1*omega)-0.02*bright)


def drift(s, gain, force, omega=0.5):
    # The source is F(t)=force*cos(phi), A=l=1. Passive drift is a chosen input.
    pull = -omega*force*response(s, omega).real / 2
    return -2*s+s/(1-s*s)+gain*pull


def barrier_energy(s):
    return -s*s/2 + 2*s**4 + math.log1p(-s*s)/2


def checks():
    omega = 0.5
    poles = [bisect_root(lambda s: (1/response(s)).real, *interval)
             for interval in [(-0.9, -0.7), (-0.7, -0.1)]]
    assert math.isclose(poles[1], -0.3767949192431123, abs_tol=1e-12)
    servo = []
    for force in (omega, 1.):
        for gain in (1., 10., 100.):
            f = lambda s: drift(s, gain, force)
            root = bisect_root(f, -0.7, -0.05)
            slope = (f(root+1e-6)-f(root-1e-6))/2e-6
            # The phase average is also obtained by explicit harmonic quadrature.
            chi = response(root)
            pull = sum(
                math.cos(phi)*(-omega**2)*(force*chi*cmath.exp(1j*phi)).real/omega
                for phi in (2*math.pi*i/256 for i in range(256))
            ) / 256
            assert math.isclose(pull,-omega*force*chi.real/2,abs_tol=1e-12)
            assert abs(f(root)) < 1e-10 and slope < 0
            servo.append(dict(force=force,gain=gain,root=root,slope=slope))
    well = math.sqrt((9-math.sqrt(17))/16)
    top = math.sqrt((9+math.sqrt(17))/16)
    barrier = barrier_energy(top)-barrier_energy(well)
    assert math.isclose(barrier, 0.2257727743, abs_tol=1e-9)
    memory_integral = (1+0.2**2)/(2*0.2)
    assert math.isclose(memory_integral, 2.6)
    # Orthogonal B,D preparations. With a(0)=D, c=qD at q=1/2.
    q = 0.5
    a_angle = math.atan2(1-q,1+q)
    c_angle = math.atan2(1+q,1-q)
    assert math.isclose(a_angle+c_angle, math.pi/2)
    return dict(resonance_crossings=poles, servo_fixed_points=servo,
                quartic_well=well, outer_barrier_position=top, outer_barrier_height=barrier,
                memory_integral=memory_integral, coherent_angles_deg=[
                    math.degrees(a_angle), math.degrees(c_angle)])


if __name__ == "__main__":
    print(json.dumps(checks(),indent=2))
