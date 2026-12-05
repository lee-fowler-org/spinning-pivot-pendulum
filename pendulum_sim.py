import numpy as np
from scipy.integrate import solve_ivp

def simulate_spinning_pendulum(
    r: float = 1.0,
    omega: float = 2.0,
    length: float = 2.0,
    g: float = 9.81,
    mass: float = 1.0,
    stiffness: float = 50000.0,
    damping: float = 50.0,
    x0: float = 0.0,
    y0: float = 0.0,
    z0: float = -1.0,
    vx0: float = 0.0,
    vy0: float = 0.0,
    vz0: float = 0.0,
    t_end: float = 10.0,
    n_points: int = 600,
):
    """
    3D pendulum with pivot spinning in a horizontal circle of radius r at angular velocity omega.
    Rope of length 'length' that goes slack (unilateral constraint via stiff spring + damping when stretched).
    Mass is treated as a point mass. Returns an orientation unit vector for each timestep suitable for aligning a display model
    (direction from the mass toward the pivot when the rope is taut; velocity direction when slack).
    Returns dict with times, pivot positions, mass positions, distances, orientations.
    """
    def pivot_pos(t):
        return np.array([r * np.cos(omega * t), r * np.sin(omega * t), 0.0])

    def pivot_vel(t):
        return np.array([-r * omega * np.sin(omega * t), r * omega * np.cos(omega * t), 0.0])

    def deriv(t, state):
        pos = state[:3]
        vel = state[3:]
        P = pivot_pos(t)
        P_dot = pivot_vel(t)
        rel = pos - P
        dist = np.linalg.norm(rel)
        acc = np.array([0.0, 0.0, -g])
        if dist > length and dist > 1e-6:
            unit = rel / dist
            stretch = dist - length
            F_spring = -stiffness * stretch * unit
            rel_vel = vel - P_dot
            radial_speed = np.dot(rel_vel, unit)
            F_damp = -damping * radial_speed * unit
            acc += (F_spring + F_damp) / mass
        return np.concatenate([vel, acc])

    y0 = np.array([x0, y0, z0, vx0, vy0, vz0], dtype=float)
    t_eval = np.linspace(0.0, t_end, n_points)
    sol = solve_ivp(
        deriv,
        [0.0, t_end],
        y0,
        t_eval=t_eval,
        method="BDF",
        rtol=1e-5,
        atol=1e-7,
        dense_output=False,
    )
    if not sol.success:
        raise RuntimeError(f"Integration failed: {sol.message}")

    times = sol.t
    mass_pos = sol.y[:3].T
    mass_vel = sol.y[3:].T
    pivot_pos_arr = np.array([pivot_pos(t) for t in times])
    distances = np.linalg.norm(mass_pos - pivot_pos_arr, axis=1)

    # Orientation for display model (unit vector)
    # When taut: from mass toward pivot (rope direction)
    # When slack: direction of velocity (or last valid / gravity if near zero)
    orientations = []
    last_orient = np.array([0.0, 0.0, -1.0])  # default downward
    for i in range(len(times)):
        dist = distances[i]
        if dist > length * 0.99 and dist > 1e-6:
            # unit vector from mass to pivot
            orient = (pivot_pos_arr[i] - mass_pos[i]) / dist
            last_orient = orient
        else:
            # slack: use velocity direction if significant
            v = mass_vel[i]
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
        "distances": distances.tolist(),
        "orientations": orientations,
        "params": {
            "r": r,
            "omega": omega,
            "length": length,
            "g": g,
            "mass": mass,
            "stiffness": stiffness,
            "damping": damping,
        },
    }
