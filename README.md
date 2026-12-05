# Spinning Pivot Pendulum Simulator

Interactive 3D web simulation of a pendulum whose attachment point spins in a horizontal circle of radius `r` at angular velocity `ω`, with optional vertical oscillation.

## Architecture

- **Backend** (Python / FastAPI + SciPy BDF): Multi-segment rope of intermediate particles connected by stiff unilateral springs. Intermediate particles have mass of 1/4" steel cable (~0.164 kg/m).
- Pivot motion: \( \mathbf{P}(t) = (r \cos(\omega t),\ r \sin(\omega t),\ R_z \cos(2\pi t / T)) \)
- **Frontend** (Three.js): Parameters include groundspeed in knots (bidirectionally synced with `ω` via \( v = \omega r \)), vertical amplitude \(R_z\) and period \(T\), trail toggle, sky + ground.

## 3D Models

Place in `static/` (gitignored):
- `aircraft.glb` — pivot. Heading follows the circle; bank \(\varphi = \arctan(v^2 / (g r))\).
- `pj.glb` — bob. Inherits orientation.

## Run

```bash
conda env create -f environment.yml
conda activate spinning-pendulum
python app.py
```

## Parameters

| Parameter | Unit | Default |
|-----------|------|---------|
| Radius `r` | m | 100 |
| `ω` | deg/s | 60 |
| Groundspeed | knots | ~116.6 (synced) |
| Length `l` | m | 182.88 |
| Segments | count | 5 |
| `R_z` | m | 0 |
| Period `T` | s | 10 |
| Mass | kg | 90 |
| ... | | |

Knots and `ω` stay consistent when either is edited (assuming constant `r`).
