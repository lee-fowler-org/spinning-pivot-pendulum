from fastapi import FastAPI, HTTPException
from fastapi.staticfiles import StaticFiles
from fastapi.responses import FileResponse
from pydantic import BaseModel
import uvicorn
from pendulum_sim import simulate_spinning_pendulum

app = FastAPI(title="Spinning Pivot Pendulum Simulator")

app.mount("/static", StaticFiles(directory="static"), name="static")

class SimParams(BaseModel):
    r: float = 1.0
    omega: float = 2.0
    length: float = 2.0
    g: float = 9.81
    mass: float = 1.0
    stiffness: float = 50000.0
    damping: float = 50.0
    x0: float = 0.5
    y0: float = 0.0
    z0: float = -1.5
    vx0: float = 0.0
    vy0: float = 1.0
    vz0: float = 0.0
    t_end: float = 15.0
    n_points: int = 800

@app.get("/")
async def root():
    return FileResponse("static/index.html")

@app.post("/simulate")
async def simulate(params: SimParams):
    try:
        result = simulate_spinning_pendulum(
            r=params.r,
            omega=params.omega,
            length=params.length,
            g=params.g,
            mass=params.mass,
            stiffness=params.stiffness,
            damping=params.damping,
            x0=params.x0,
            y0=params.y0,
            z0=params.z0,
            vx0=params.vx0,
            vy0=params.vy0,
            vz0=params.vz0,
            t_end=params.t_end,
            n_points=params.n_points,
        )
        return result
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

if __name__ == "__main__":
    uvicorn.run(app, host="0.0.0.0", port=8000)
