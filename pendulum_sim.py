import numpy as np
from scipy.integrate import solve_ivp

# Linear density of 1/4" steel cable: ~0.11 lbs/ft
CABLE_DENSITY_KG_PER_M = 0.11 * 0.45359237 / 0.3048  # ≈ 0.1637 kg/m

def simulate_spinning_pendulum(
    r: float = 100.0,
    omega: float = 1.047,  # ~60 deg/s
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
    3D pendulum with spinning pivot and multi-segment rope (chain of intermediate particles
    connected by stiff unilateral springs). Intermediate particles have mass approximating
    a 1/4" steel cable.
    """
    if num_segments < 1:
        num_segments = 1
    num_inter = max(0, num_segments - 1)
    rest_len = length / num_segments

    total_cable_mass = CABLE_DENSITY_KG_PER_M * length
    mass_inter = total_cable_mass / num_inter if num_inter > 0 else 0.0

    def pivot_pos(t):
        return np.array([r * np.cos(omega * t), r * np.sin(omega * t), 0.0])

    def pivot_vel(t):
        return np.array([-r * omega * np.sin(omega * t), r * omega * np.cos(omega * t), 0.0])

    # Clamp initial mass position so distance to initial pivot <= length
    P0 = pivot_pos(0.0)
    init_rel = np.array([x0, y0, z0]) - P0
    init_dist = np.linalg.norm(init_rel)
    if init_dist > length and init_dist > 1e-8:
        scale = length / init_dist
        x0, y0, z0 = (P0 + init_rel * scale).tolist()

    # Initial positions: evenly space intermediate particles along the line from pivot to mass
    # State layout: for each of (num_inter + 1) particles: [x,y,z, vx,vy,vz]
    # Last particle is the bob
    n_particles = num_inter + 1
    state0 = np.zeros(n_particles * 6)
    bob_pos0 = np.array([x0, y0, z0])
    for i in range(n_particles):
        frac = (i + 1) / num_segments  # 1/num_segments ... 1.0
        pos = P0 + frac * (bob_pos0 - P0)
        state0[i*6 : i*6+3] = pos
        # initial velocity 0 for intermediates, bob gets user velocity
        if i == n_particles - 1:
            state0[i*6+3 : i*6+6] = [vx0, vy0, vz0]

    def spring_force(pos_a, vel_a, pos_b, vel_b, rest, m_b):
        """Force on particle b from spring connecting a to b (unilateral)."""
        rel = pos_b - pos_a
        dist = np.linalg.norm(rel)
        if dist < 1e-8 or dist <= rest:
            return np.zeros(3)
        unit = rel / dist
        stretch = dist - rest
        rel_vel = vel_b - vel_a
        radial_speed = np.dot(rel_vel, unit)
        F = -stiffness * stretch * unit - damping * radial_speed * unit
        return F / m_b if m_b > 0 else np.zeros(3)

    def deriv(t, state):
        P = pivot_pos(t)
        P_dot = pivot_vel(t)
        accs = np.zeros((n_particles, 3))

        # Extract positions and velocities
        poss = state[0::6].reshape(n_particles, 3) if False else \
               np.array([state[i*6:i*6+3] for i in range(n_particles)])
        vels = np.array([state[i*6+3:i*6+6] for i in range(n_particles)])

        # Gravity on all free particles
        for i in range(n_particles):
            accs[i] = np.array([0.0, 0.0, -g])

        # Spring from pivot to first intermediate (or directly to bob if no inter)
        if num_inter == 0:
            # single segment: pivot to bob
            accs[0] += spring_force(P, P_dot, poss[0], vels[0], rest_len, mass)
        else:
            # pivot to first inter
            accs[0] += spring_force(P, P_dot, poss[0], vels[0], rest_len, mass_inter)
            # between intermediates
            for i in range(num_inter - 1):
                accs[i+1] += spring_force(poss[i], vels[i], poss[i+1], vels[i+1], rest_len, mass_inter)
                # reaction on previous (Newton 3)
                accs[i] -= spring_force(poss[i], vels[i], poss[i+1], vels[i+1], rest_len, mass_inter) * (mass_inter / mass_inter if mass_inter > 0 else 0)
            # last inter to bob
            last = num_inter - 1
            F_on_bob = spring_force(poss[last], vels[last], poss[-1], vels[-1], rest_len, mass)
            accs[-1] += F_on_bob
            # reaction on last inter
            if mass_inter > 0:
                accs[last] -= F_on_bob * (mass / mass_inter)

        # Flatten accelerations back to state derivative
        dstate = np.zeros_like(state)
        for i in range(n_particles):
            dstate[i*6 : i*6+3] = vels[i]
            dstate[i*6+3 : i*6+6] = accs[i]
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
        dense_output=False,
    )
    if not sol.success:
        raise RuntimeError(f"Integration failed: {sol.message}")

    times = sol.t
    # Extract bob (last particle)
    bob_idx = n_particles - 1
    mass_pos = np.array([sol.y[bob_idx*6:bob_idx*6+3, k] for k in range(len(times))])
    mass_vel = np.array([sol.y[bob_idx*6+3:bob_idx*6+6, k] for k in range(len(times))])

    # All particle positions over time: list of arrays or 3D
    all_positions = []
    for i in range(n_particles):
        pos_i = np.array([sol.y[i*6:i*6+3, k] for k in range(len(times))])
        all_positions.append(pos_i.tolist())

    pivot_pos_arr = np.array([pivot_pos(t) for t in times])

    # Orientation of bob: direction of last segment (from previous particle or pivot to bob)
    orientations = []
    last_orient = np.array([0.0, 0.0, -1.0])
    for k in range(len(times)):
        if num_inter == 0:
            prev = pivot_pos_arr[k]
        else:
            prev = np.array(all_positions[num_inter-1][k])
        rel = mass_pos[k] - prev
        dist = np.linalg.norm(rel)
        if dist > 1e-6:
            orient = rel / dist  # from prev to bob, or we can reverse for "pointing up the rope"
            # User previously had from mass toward pivot; for model, either is fine. Keep consistent: toward pivot/prev
            orient = -orient  # from bob toward previous (up the rope)
            last_orient = orient
        else:
            v = mass_vel[k]
            speed = np.linalg.norm(v)
            if speed > 1e-4:
                orient = v / speed
                last_orient = orient
            else:
                orient = last_orient
        orientations.append(orient.tolist())

    return {
        "times": times.tolist(),
        "pivot": pivot_pos_arr.tolist(),
        "mass": mass_pos.tolist(),
        "velocities": mass_vel.tolist(),
        "particles": all_positions,  # list of position lists for each particle (intermediates + bob)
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
            "mass_inter": mass_inter,
            "cable_density": CABLE_DENSITY_KG_PER_M,
        },
    }
