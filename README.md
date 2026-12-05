# Spinning Pivot Pendulum Simulator

Interactive 3D web simulation of a pendulum whose attachment point spins in a horizontal circle of radius `r` at angular velocity `ω`. The rope of length `l` allows slack (unilateral constraint).

## Architecture

- **Backend** (Python / FastAPI): Numerical integration of the equations of motion using SciPy's `solve_ivp` with the BDF method (handles stiff springs well).
- Rope modeled as a stiff spring + damper that only activates when the distance from mass to pivot exceeds `l`. This approximates a steel cable while permitting slack.
- Mass is a point mass. Each timestep also returns an **orientation** unit vector (rope direction when taut, velocity direction when slack) so you can align a display model with the bob.
- **Frontend** (Three.js): Web page to set initial conditions and parameters (including mass), then animate the resulting trajectory in 3D with orbit controls, trail, and taut/slack visual feedback.

All user-facing units are metric. Angular velocity is entered and displayed in **deg/s** (converted to rad/s for the physics).

The initial position of the point-mass is always directly below the pivot at distance `l` (pivot starts at `(r, 0, 0)`, so mass starts at `(r, 0, -l)`). This is not user-configurable.

## 3D Models

Place these files in the `static/` directory (they are gitignored):

- `aircraft.glb` — used for the spinning pivot. Oriented along the circular path with coordinated-turn bank angle φ = arctan(v² / (g r)).
- `pj.glb` — used for the point-mass bob. Inherits the simulation orientation vector.

If the models are missing, simple spheres are used as fallbacks. Adjust the scale factors in `static/index.html` if your models are the wrong size.

## Run (conda)

```bash
conda env create -f environment.yml
conda activate spinning-pendulum
python app.py
```

Open http://localhost:8000 in a browser.

## Parameters (metric)

| Parameter | Unit | Default |
|-----------|------|---------|
| Pivot radius `r` | m | 100 |
| Angular velocity `ω` | deg/s | 60 |
| Rope length `l` | m | 182.88 (600 ft) |
| Gravity `g` | m/s² | 9.81 (1 g) |
| Mass `m` | kg | 90 |
| Spring stiffness `k` | N/m | 50000 |
| Damping `c` | N·s/m | 50 |
| Initial velocity | m/s | (0, 10, 0) |

Initial position is fixed at `(r, 0, -l)`.

The JSON response includes `orientations` (list of unit vectors) and `velocities` for each time step, plus `params.mass`.

## Extensions

- **Multi-segment rope**: Extend the state vector to N intermediate particles connected by stiff springs. Or switch to PyBullet / MuJoCo for rigid-body segments with spherical joints (fixed length) or distance constraints.
- **PyBullet version**: Create a chain of small rigid bodies linked by point-to-point constraints; drive the top body in a circle. For slack, use a unilateral distance limit or soft constraint.
- **Higher fidelity**: Implicit integrators, event detection for taut/slack transitions, or full multibody dynamics.
- **Visualization**: Export to Blender for offline high-quality rendering; or use Plotly / Bokeh for simpler 3D if preferred.

The current single-segment spring model is stable for the demonstrated stiffness values thanks to BDF.
