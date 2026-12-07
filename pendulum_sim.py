import numpy as np
from scipy.integrate import solve_ivp

# Linear density of 1/4" steel cable: ~0.11 lbs/ft ≈ 0.1637 kg/m
CABLE_DENSITY_KG_PER_M = 0.11 * 0.45359237 / 0.3048
GROUND_Z = -200.0

def simulate_spinning_pendulum(
    r: float = 100.0,
    omega: float = 1.047,
    length: float = 182.88,
    g: float = 9.81,
    mass: float = 90.0,
    stiffness: float = 50000.0,
    damping: float = 2000.0,
    x0: float = 100.0,
    y0: float = 0.0,
    z0: float = -182.88,
    vx0: float = 0.0,
    vy0: float = 0.0,
    vz0: float = 0.0,
    t_end: float = 30.0,
    n_points: int = 1200,
    num_segments: int = 5,
    rz: float = 0.0,
    period: float = 10.0,
    shear_time: float = None,
):
    """
    Multi-segment rope with spinning + vertically oscillating pivot.
    If shear_time is given, the connection from the pivot to the cable is
    released smoothly around that time; the cable + PJ then fly free while
    remaining connected to each other.
    Ground interaction (normal, friction) and air drag are always active.
    Cable segments have lower ground friction than the PJ (less contact area).
    """
    num_segments = max(1, int(num_segments))
    num_inter = max(0, num_segments - 1)
    rest_len = length / float(num_segments)

    total_cable_mass = CABLE_DENSITY_KG_PER_M * length
    mass_inter = total_cable_mass / num_inter if num_inter > 0 else 0.0

    omega_z = (2.0 * np.pi / period) if period > 1e-6 else 0.0

    # Milder ground / aero parameters
    normal_k = 1.5e4
    normal_c = 600.0
    mu_pj = 0.7            # body-like friction for the PJ
    mu_cable = 0.12        # much lower for thin cable segments
    air_drag_coeff = 0.02
    friction_smooth = 0.5
    shear_ramp = 0.3

    def pivot_pos(t):
        z = rz * np.cos(omega_z * t) if omega_z != 0 else 0.0
        return np.array([r * np.cos(omega * t), r * np.sin(omega * t), z])

    def pivot_vel(t):
        vz = -rz * omega_z * np.sin(omega_z * t) if omega_z != 0 else 0.0
        return np.array([-r * omega * np.sin(omega * t), r * omega * np.cos(omega * t), vz])

    def shear_factor(t):
        if shear_time is None:
            return 1.0
        if t < shear_time:
            return 1.0
        if t > shear_time + shear_ramp:
            return 0.0
        u = (t - shear_time) / shear_ramp
        return 1.0 - (3*u*u - 2*u*u*u)

    P0 = pivot_pos(0.0)
    init_rel = np.array([x0, y0, z0], dtype=float) - P0
    init_dist = np.linalg.norm(init_rel)
    if init_dist > length and init_dist > 1e-8:
        scale = length / init_dist
        clamped = P0 + init_rel * scale
        x0, y0, z0 = clamped.tolist()

    n_particles = num_inter + 1
    state0 = np.zeros(n_particles * 6)
    bob_pos0 = np.array([x0, y0, z0])

    for i in range(n_particles):
        frac = (i + 1) / float(num_segments)
        pos = P0 + frac * (bob_pos0 - P0)
        state0[i*6:i*6+3] = pos

        R_i = np.hypot(pos[0], pos[1])
        if R_i > 1e-6:
            tang = np.array([-pos[1], pos[0], 0.0]) / R_i
            vel = omega * R_i * tang
        else:
            vel = np.zeros(3)

        if i == n_particles - 1:
            state0[i*6+3:i*6+6] = [vx0, vy0, vz0]
        else:
            state0[i*6+3:i*6+6] = vel

    def get_force(pos_a, vel_a, pos_b, vel_b, rest):
        rel = pos_b - pos_a
        dist = np.linalg.norm(rel)
        if dist < 1e-8:
            return np.zeros(3)

        unit = rel / dist
        stretch = dist - rest

        blend_width = 0.02 * rest
        if stretch <= -blend_width:
            return np.zeros(3)
        elif stretch < 0:
            factor = (stretch + blend_width) / blend_width
        else:
            factor = 1.0

        rel_vel = vel_b - vel_a
        radial_speed = np.dot(rel_vel, unit)

        F_spring = -stiffness * max(stretch, 0.0) * unit
        F_damp = -damping * radial_speed * unit
        return factor * (F_spring + F_damp)

    def deriv(t, state):
        P = pivot_pos(t)
        P_dot = pivot_vel(t)
        poss = [state[i*6:i*6+3] for i in range(n_particles)]
        vels = [state[i*6+3:i*6+6] for i in range(n_particles)]
        forces = [np.zeros(3) for _ in range(n_particles)]

        for i in range(n_particles):
            m = mass_inter if i < num_inter else mass
            forces[i] += np.array([0.0, 0.0, -g * m])

            v = vels[i]
            spd = np.linalg.norm(v)
            if spd > 1e-4:
                forces[i] -= air_drag_coeff * spd * v

            z = poss[i][2]
            if z < GROUND_Z:
                penetration = GROUND_Z - z
                vz = vels[i][2]
                fn = normal_k * penetration - normal_c * min(vz, 0.0)
                forces[i][2] += fn

                # Lower friction on cable segments than on the PJ
                mu = mu_pj if i == n_particles - 1 else mu_cable
                vh = vels[i][:2]
                vh_spd = np.linalg.norm(vh)
                if fn > 0 and vh_spd > 1e-6:
                    smooth = np.tanh(vh_spd / friction_smooth)
                    friction_mag = mu * fn * smooth
                    forces[i][0] -= friction_mag * vh[0] / vh_spd
                    forces[i][1] -= friction_mag * vh[1] / vh_spd

        sf = shear_factor(t)
        if sf > 1e-6:
            F = get_force(P, P_dot, poss[0], vels[0], rest_len)
            forces[0] += sf * F

        if num_inter > 0:
            for i in range(num_inter - 1):
                F = get_force(poss[i], vels[i], poss[i+1], vels[i+1], rest_len)
                forces[i+1] += F
                forces[i] -= F
            F = get_force(poss[num_inter-1], vels[num_inter-1], poss[-1], vels[-1], rest_len)
            forces[-1] += F
            forces[num_inter-1] -= F

        dstate = np.zeros_like(state)
        for i in range(n_particles):
            m = mass_inter if i < num_inter else mass
            acc = forces[i] / m if m > 0 else np.zeros(3)
            dstate[i*6:i*6+3] = vels[i]
            dstate[i*6+3:i*6+6] = acc
        return dstate

    t_eval = np.linspace(0.0, t_end, n_points)
    sol = solve_ivp(
        deriv,
        [0.0, t_end],
        state0,
        t_eval=t_eval,
        method="Radau",
        rtol=2e-3,
        atol=2e-3,
        max_step=0.1,
    )
    if not sol.success:
        raise RuntimeError(f"Integration failed: {sol.message}")

    times = sol.t
    bob_idx = n_particles - 1
    mass_pos = np.stack([sol.y[bob_idx*6:bob_idx*6+3, k] for k in range(len(times))])
    mass_vel = np.stack([sol.y[bob_idx*6+3:bob_idx*6+6, k] for k in range(len(times))])

    all_positions = []
    for i in range(n_particles):
        pos_i = np.stack([sol.y[i*6:i*6+3, k] for k in range(len(times))])
        all_positions.append(pos_i.tolist())

    pivot_pos_arr = np.array([pivot_pos(t) for t in times])

    orientations = []
    last_orient = np.array([0.0, 0.0, -1.0])
    for k in range(len(times)):
        prev = pivot_pos_arr[k] if num_inter == 0 else np.array(all_positions[num_inter-1][k])
        rel = mass_pos[k] - prev
        dist = np.linalg.norm(rel)
        if dist > 1e-6:
            orient = -(rel / dist)
            last_orient = orient
        else:
            v = mass_vel[k]
            spd = np.linalg.norm(v)
            if spd > 1e-4:
                last_orient = v / spd
            orient = last_orient
        orientations.append(orient.tolist())

    return {
        "times": times.tolist(),
        "pivot": pivot_pos_arr.tolist(),
        "mass": mass_pos.tolist(),
        "velocities": mass_vel.tolist(),
        "particles": all_positions,
        "orientations": orientations,
        "params": {
            "r": r,
            "omega": omega,
            "length": length,
            "g": g,
            "mass": mass,
            "stiffness": stiffness,
            "damping": damping,
            "num_segments": num_segments,
            "mass_inter": float(mass_inter),
            "cable_density": CABLE_DENSITY_KG_PER_M,
            "rz": rz,
            "period": period,
            "shear_time": shear_time,
            "ground_z": GROUND_Z,
        },
    }
