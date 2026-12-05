import numpy as np
from scipy.integrate import solve_ivp

# Linear density of 1/4" steel cable: ~0.11 lbs/ft ≈ 0.1637 kg/m
CABLE_DENSITY_KG_PER_M = 0.11 * 0.45359237 / 0.3048

def simulate_spinning_pendulum(
    r: float = 100.0,
    omega: float = 1.047,
    length: float = 182.88,
    g: float = 9.81,
    mass: float = 90.0,
    stiffness: float = 50000.0,
    damping: float = 50.0,
    x0: float = 100.0,
    y0: float = 0.0,
    z0: float = -182.88,
    vx0: float = 0.0,
    vy0: float = 0.0,
    vz0: float = 0.0,
    t_end: float = 30.0,
    n_points: int = 1200,
    num_segments: int = 5,
):
    """
    Multi-segment rope: chain of intermediate particles connected by stiff unilateral springs.
    Intermediate particles have mass of 1/4" steel cable distributed along the length.
    """
    num_segments = max(1, int(num_segments))
    num_inter = max(0, num_segments - 1)
    rest_len = length / float(num_segments)

    total_cable_mass = CABLE_DENSITY_KG_PER_M * length
    mass_inter = total_cable_mass / num_inter if num_inter > 0 else 0.0

    def pivot_pos(t):
        return np.array([r * np.cos(omega * t), r * np.sin(omega * t), 0.0])

    def pivot_vel(t):
        return np.array([-r * omega * np.sin(omega * t), r * omega * np.cos(omega * t), 0.0])

    # Clamp initial end position so dist to initial pivot <= length
    P0 = pivot_pos(0.0)
    init_rel = np.array([x0, y0, z0], dtype=float) - P0
    init_dist = np.linalg.norm(init_rel)
    if init_dist > length and init_dist > 1e-8:
        scale = length / init_dist
        clamped = P0 + init_rel * scale
        x0, y0, z0 = clamped.tolist()

    n_particles = num_inter + 1  # intermediates + bob
    state0 = np.zeros(n_particles * 6)
    bob_pos0 = np.array([x0, y0, z0])
    for i in range(n_particles):
        frac = (i + 1) / float(num_segments)
        pos = P0 + frac * (bob_pos0 - P0)
        state0[i*6:i*6+3] = pos
        if i == n_particles - 1:
            state0[i*6+3:i*6+6] = [vx0, vy0, vz0]

    def get_force(pos_a, vel_a, pos_b, vel_b, rest):
        """Return force vector on b (and -force on a). Zero if slack."""
        rel = pos_b - pos_a
        dist = np.linalg.norm(rel)
        if dist < 1e-8 or dist <= rest:
            return np.zeros(3)
        unit = rel / dist
        stretch = dist - rest
        rel_vel = vel_b - vel_a
        radial_speed = np.dot(rel_vel, unit)
        return -stiffness * stretch * unit - damping * radial_speed * unit

    def deriv(t, state):
        P = pivot_pos(t)
        P_dot = pivot_vel(t)
        poss = [state[i*6:i*6+3] for i in range(n_particles)]
        vels = [state[i*6+3:i*6+6] for i in range(n_particles)]
        forces = [np.zeros(3) for _ in range(n_particles)]

        # Gravity
        for i in range(n_particles):
            forces[i] += np.array([0.0, 0.0, -g * (mass_inter if i < num_inter else mass)])

        # Springs
        if num_inter == 0:
            # pivot -- bob
            F = get_force(P, P_dot, poss[0], vels[0], rest_len)
            forces[0] += F
        else:
            # pivot -- first inter
            F = get_force(P, P_dot, poss[0], vels[0], rest_len)
            forces[0] += F
            # inter to inter
            for i in range(num_inter - 1):
                F = get_force(poss[i], vels[i], poss[i+1], vels[i+1], rest_len)
                forces[i+1] += F
                forces[i] -= F
            # last inter -- bob
            F = get_force(poss[num_inter-1], vels[num_inter-1], poss[-1], vels[-1], rest_len)
            forces[-1] += F
            forces[num_inter-1] -= F

        # Accelerations = forces / masses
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
        method="BDF",
        rtol=1e-4,
        atol=1e-6,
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
            orient = -(rel / dist)  # from bob toward previous particle (up the rope)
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
        },
    }
