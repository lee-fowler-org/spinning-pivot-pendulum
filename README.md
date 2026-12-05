# Spinning Pivot Pendulum Simulator

Interactive 3D web simulation of a pendulum whose attachment point spins in a horizontal circle of radius `r` at angular velocity `ω`. The rope of length `l` is modeled as a multi-segment chain that allows slack.

## Architecture

- **Backend** (Python / FastAPI + SciPy BDF): Multi-segment rope consisting of intermediate particles connected by stiff unilateral springs. Intermediate particles have mass corresponding to a 1/4" steel cable (~0.164 kg/m). The bob is a point mass.
- Each timestep returns an **orientation** unit vector for the bob (direction up the last segment when taut).
- **Frontend** (Three.js): Sets parameters including initial position (clamped so distance from pivot ≤ `l`), then animates the trajectory with a polyline rope, orbit controls, trail, and taut/slack coloring.

All user-facing units are metric. Angular velocity is entered in **deg/s**.

## 3D Models

Place in `static/` (gitignored):

- `aircraft.glb` — spinning pivot. Heading follows the circle; bank angle φ = arctan(v² / (g r)) for a coordinated turn.
- `pj.glb` — bob. Inherits the simulation orientation.

## Run (conda)

```bash
conda env create -f environment.yml
conda activate spinning-pendulum
python app.py
```

Open http://localhost:8000.

## Parameters (metric)

| Parameter | Unit | Default |
|-----------|------|---------|
| Pivot radius `r` | m | 100 |
| Angular velocity `ω` | deg/s | 60 |
| Rope length `l` | m | 182.88 (600 ft) |
| Segments | count | 5 (minimum) |
| Gravity `g` | m/s² | 9.81 |
| Mass `m` | kg | 90 |
| Stiffness `k` | N/m | 50000 |
| Damping `c` | N·s/m | 50 |
| Initial position | m | (100, 0, -182.88) — clamped to ≤ l |
| Initial velocity | m/s | (0, 10, 0) |

Cable linear density ≈ 0.164 kg/m is used to set intermediate particle masses.

The JSON includes `particles` (positions of all intermediate points + bob), `orientations`, and `params`.
